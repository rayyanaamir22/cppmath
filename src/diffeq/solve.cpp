/**
 * @file solve.cpp
 * @brief Solving ordinary differential equations: classical exact methods, then numerical integration.
 */
#include "cppmath/diffeq/solve.hpp"
#include "cppmath/diffeq/existence.hpp"
#include "internal.hpp"
#include "cppmath/algebra/expression.hpp"
#include "cppmath/algebra/factor_rational.hpp"
#include "cppmath/algebra/roots.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/calculus/integrate.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/ValueInterpretation.hpp"
#include "cppmath/core/Variable.hpp"
#include "cppmath/solve/solve.hpp"
#include "cppmath/utils/format.hpp"
#include <cmath>
#include <optional>
#include <stdexcept>

namespace cppmath {
namespace diffeq {

namespace detail {
std::optional<std::vector<core::ExprPtr>> isolate(const core::Expression& relation_lhs, const core::Expression& relation_rhs,
                                                  const std::string& var);
} // namespace detail

namespace {
using algebra::RationalPolynomial;
using core::Expression;
using core::ExprPtr;
using number_theory::BigInteger;
using number_theory::BigRational;
namespace b = core::build;

// ---- small helpers ----------------------------------------------------------------------------------------------

std::string constant_name(unsigned i) {
    static const char* const subscripts[] = {"₀", "₁", "₂", "₃", "₄", "₅", "₆", "₇", "₈", "₉"};
    return i < 10 ? std::string("C") + subscripts[i] : "C_" + std::to_string(i);
}

bool is_literal(const Expression& e, double v) {
    auto* c = dynamic_cast<const core::Constant*>(&e);
    return c && c->value() == v;
}

const core::Apply* as(const Expression& e, const char* name) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    return a && a->op().name() == name ? a : nullptr;
}

ExprPtr substitute(const Expression& e, const std::string& name, const Expression& value) {
    core::Substitution s;
    s.bind(name, value);
    return s.apply(e);
}

// exp(a) * exp(b) = exp(a + b) inside each product, and exp(0) = 1: what makes e^{-x} (x e^{x} - e^{x}) come out as
// x - 1. Sums are rebuilt term by term.
ExprPtr merge_exponentials(const Expression& e) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return e.clone();
    if (a->op().name() == "mul") {
        std::vector<ExprPtr> others, exponents, divisors;
        std::function<void(const Expression&)> flatten = [&](const Expression& f) {
            if (const auto* m = as(f, "mul")) {
                flatten(*m->args()[0]);
                flatten(*m->args()[1]);
            } else if (const auto* d = as(f, "div")) {   // e^{-2x} (e^{2x} / 2): the exponential may be in a numerator
                flatten(*d->args()[0]);
                divisors.push_back(merge_exponentials(*d->args()[1]));
            } else if (const auto* x = as(f, "exp")) {
                exponents.push_back(x->args()[0]->clone());
            } else {
                others.push_back(merge_exponentials(f));
            }
        };
        flatten(e);
        if (exponents.size() >= 2) {
            ExprPtr sum = std::move(exponents[0]);
            for (std::size_t i = 1; i < exponents.size(); ++i) sum = b::add(std::move(sum), std::move(exponents[i]));
            ExprPtr power = core::combine_like_terms(*sum);
            ExprPtr out = is_literal(*power, 0) ? nullptr : b::exp(std::move(power));
            for (auto& o : others) out = out ? b::mul(std::move(o), std::move(out)) : std::move(o);
            if (!out) out = b::num(1);
            for (auto& d : divisors) out = b::div(std::move(out), std::move(d));
            return core::simplify(*out);
        }
    }
    std::vector<ExprPtr> args;
    for (const auto& k : a->args()) args.push_back(merge_exponentials(*k));
    return core::simplify(*std::make_unique<core::Apply>(a->op(), std::move(args)));
}

// factor * (t1 + t2 - t3) as factor * t1 + factor * t2 - factor * t3, so exponentials in each term can merge.
ExprPtr distribute(const Expression& factor, const Expression& sum) {
    if (const auto* a = as(sum, "add")) return b::add(distribute(factor, *a->args()[0]), distribute(factor, *a->args()[1]));
    if (const auto* a = as(sum, "sub")) return b::sub(distribute(factor, *a->args()[0]), distribute(factor, *a->args()[1]));
    if (const auto* a = as(sum, "neg")) return b::neg(distribute(factor, *a->args()[0]));
    return b::mul(factor.clone(), sum.clone());
}

// The shorter of simplify's form and combine_like_terms', with exponentials merged.
ExprPtr tidy(const Expression& e) {
    ExprPtr merged = merge_exponentials(*core::simplify(e));
    ExprPtr gathered = core::combine_like_terms(*merged);
    return core::node_count(*gathered) < core::node_count(*merged) ? std::move(gathered) : std::move(merged);
}

// Sample values for the variables of a check: x, y and the constants.
core::Environment<double> sample_env(const std::vector<std::string>& names, int i) {
    static const double values[] = {0.37, 1.21, -0.83, 2.07, -1.46, 0.69, 1.73, -0.29};
    core::Environment<double> env;
    for (std::size_t k = 0; k < names.size(); ++k) env.bind(names[k], values[(i + 3 * k) % 8] + 0.11 * static_cast<double>(k));
    return env;
}

// ---- verification -------------------------------------------------------------------------------------------------

// The residual with y, y', ... replaced by Y and its derivatives.
ExprPtr plug(const Ode& ode, const Expression& Y) {
    core::Substitution s;
    ExprPtr d = Y.clone();
    for (unsigned k = 0; k <= ode.order; ++k) {
        s.bind(primed(ode.dependent, k), *d);
        if (k < ode.order) d = calculus::differentiate(*d, ode.independent);
    }
    return core::simplify(*s.apply(*ode.residual()));
}

bool verify_explicit(const Ode& ode, const Expression& Y, const std::vector<std::string>& constants) {
    const ExprPtr r = plug(ode, Y);
    if (is_literal(*r, 0)) return true;
    std::vector<std::string> names = {ode.independent};
    names.insert(names.end(), constants.begin(), constants.end());
    for (const auto& v : core::free_variables(*r))
        if (std::find(names.begin(), names.end(), v) == names.end()) names.push_back(v);   // parameters
    int checked = 0;
    for (int i = 0; i < 8; ++i) {
        const auto env = sample_env(names, i);
        try {
            const double res = core::evaluate_real(*r, env), scale = std::fabs(core::evaluate_real(Y, env));
            if (!std::isfinite(res)) continue;
            if (std::fabs(res) > 1e-7 * (1 + scale)) return false;
            ++checked;
        } catch (const std::exception&) {
        }
    }
    return checked >= 3;
}

// An implicit solution R(x, y) = 0 satisfies y' = -R_x / R_y; compared with y' = g at sample points.
bool verify_implicit(const Ode& ode, const Expression& R, const Expression& g) {
    const ExprPtr Rx = calculus::differentiate(R, ode.independent), Ry = calculus::differentiate(R, ode.dependent);
    const ExprPtr slope = b::neg(b::div(Rx->clone(), Ry->clone()));
    std::vector<std::string> names = {ode.independent, ode.dependent};
    for (const auto* e : {&R, &g})
        for (const auto& v : core::free_variables(*e))
            if (std::find(names.begin(), names.end(), v) == names.end()) names.push_back(v);
    int checked = 0;
    for (int i = 0; i < 8; ++i) {
        const auto env = sample_env(names, i);
        try {
            const double want = core::evaluate_real(g, env), got = core::evaluate_real(*slope, env);
            if (!std::isfinite(want) || !std::isfinite(got)) continue;
            if (std::fabs(want - got) > 1e-7 * (1 + std::fabs(want))) return false;
            ++checked;
        } catch (const std::exception&) {
        }
    }
    return checked >= 3;
}

// ---- solving a relation for y ---------------------------------------------------------------------------------------

// ---- steps ------------------------------------------------------------------------------------------------------------

using core::StepLog;

std::string tex(const Expression& e) { return core::step_latex(e); }
std::string tex_eq(const Expression& l, const Expression& r) { return tex(*b::eq(l.clone(), r.clone())); }
std::string tex_answer(const OdeSolution& s) { return core::drop_negation_brackets(s.toLatex()); }

// Records a method's steps, and takes them back if the method turns out not to apply.
struct Attempt {
    StepLog* log;
    std::optional<StepLog::Checkpoint> mark;
    bool kept = false;
    explicit Attempt(StepLog* l) : log(l) {
        if (log) mark = log->checkpoint();
    }
    ~Attempt() {
        if (log && !kept) log->rollback(*mark);
    }
    void add(std::string title, std::string latex, std::string detail = "") {
        if (log) log->add(std::move(title), std::move(latex), std::move(detail));
    }
    OdeSolution keep(OdeSolution s) {
        kept = true;
        return s;
    }
};

// ---- first-order methods ------------------------------------------------------------------------------------------

struct Found {
    OdeSolution solution;
    std::optional<std::vector<ExprPtr>> general;   // explicit general solutions, if any
    ExprPtr relation_lhs, relation_rhs;            // implicit: lhs = rhs, if explicit failed
};

OdeSolution blank(const Ode& ode, std::string method) {
    OdeSolution s;
    s.dependent = ode.dependent;
    s.independent = ode.independent;
    s.method = std::move(method);
    return s;
}

// An answer from a relation lhs(x, y) = rhs(x, y, C₁): explicit if y can be isolated, implicit otherwise.
OdeSolution from_relation(const Ode& ode, ExprPtr lhs, ExprPtr rhs, const Expression& g, std::string method) {
    OdeSolution s = blank(ode, std::move(method));
    s.constants = {constant_name(1)};
    if (auto ys = detail::isolate(*lhs, *rhs, ode.dependent)) {
        s.form = Form::Explicit;
        s.verified = true;
        for (auto& y : *ys) {
            ExprPtr t = tidy(*y);
            s.verified = s.verified && verify_explicit(ode, *t, s.constants);
            s.branches.push_back(ExprRef(std::move(t)));
        }
        return s;
    }
    s.form = Form::Implicit;
    s.relation = ExprRef(b::eq(core::simplify(*lhs), core::simplify(*rhs)));
    s.verified = verify_implicit(ode, *b::sub(lhs->clone(), rhs->clone()), g);
    return s;
}

// log|u| as log(u): in an integrating factor e^{∫p}, |u| and u differ by a constant sign, which cancels.
ExprPtr without_abs_in_logs(const Expression& e) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return e.clone();
    if (a->op().name() == "log")
        if (const auto* inside = as(*a->args()[0], "abs")) return b::log(inside->args()[0]->clone());
    std::vector<ExprPtr> args;
    for (const auto& k : a->args()) args.push_back(without_abs_in_logs(*k));
    return std::make_unique<core::Apply>(a->op(), std::move(args));
}

std::optional<OdeSolution> linear_first_order(const Ode& ode, const Expression& g, StepLog* log) {
    const std::string& x = ode.independent;
    const std::string& y = ode.dependent;
    // y' = g = q - p y
    const ExprPtr p = core::simplify(*b::neg(calculus::differentiate(g, y)));
    if (core::contains_variable(*p, y)) return std::nullopt;
    const ExprPtr q = core::simplify(*substitute(g, y, core::Constant(0)));
    try {
        const ExprPtr P = without_abs_in_logs(*calculus::antiderivative(*p, x));
        const ExprPtr decay = b::exp(b::neg(P->clone()));                                   // 1 / μ
        const ExprPtr I = calculus::antiderivative(*b::mul(b::exp(P->clone()), q->clone()), x);   // ∫ μ q
        // y = (C + I) / μ: over a common divisor when μ is algebraic (x), term by term when its exponentials can cancel.
        const ExprPtr factor = core::simplify(*b::exp(P->clone()));
        const bool algebraic = !as(*factor, "exp") && core::contains_variable(*factor, x);
        ExprPtr Y = algebraic ? b::div(b::add(I->clone(), b::var(constant_name(1))), factor->clone())
                              : b::add(b::mul(b::var(constant_name(1)), decay->clone()), distribute(*decay, *I));
        OdeSolution s = blank(ode, "exact: linear first order, integrating factor");
        s.constants = {constant_name(1)};
        ExprPtr t = tidy(*Y);
        s.verified = verify_explicit(ode, *t, s.constants);
        s.branches.push_back(ExprRef(std::move(t)));
        Attempt steps(log);
        const ExprPtr dy = b::derivative(y, {x}), C = b::var(constant_name(1));
        if (is_literal(*p, 0)) {
            steps.add("Integrate both sides", y + " = \\int " + tex(*q) + " \\, d" + x + " = " + tex(*s.branches[0]),
                      "the right side doesn't involve $" + y + "$");
            return steps.keep(std::move(s));
        }
        steps.add("Write it in the standard form", tex_eq(*core::simplify(*b::add(dy->clone(), b::mul(p->clone(), b::var(y)))), *q),
                  "linear: $\\frac{d" + y + "}{d" + x + "} + p\\,y = q$, with $p = " + tex(*p) + "$ and $q = " + tex(*q) + "$");
        steps.add("Find the integrating factor", "\\mu = e^{\\int p \\, d" + x + "} = " + tex(*factor));
        steps.add("Multiply by it and integrate",
                  "\\mu\\,y = \\int \\mu\\,q \\, d" + x + " = " + tex(*tidy(*b::add(I->clone(), C->clone()))),
                  "the left side becomes $\\frac{d}{d" + x + "}\\left(\\mu\\,y\\right)$");
        steps.add("Divide by the integrating factor", tex_answer(s));
        return steps.keep(std::move(s));
    } catch (const std::invalid_argument&) {   // an integral with no rule
        return std::nullopt;
    }
}

// g as A(x) * B(y), if its factors split that way.
bool split(const Expression& g, const std::string& x, const std::string& y, ExprPtr& A, ExprPtr& B) {
    std::vector<std::pair<ExprPtr, bool>> factors;   // (factor, in the numerator)
    double sign = 1;
    std::function<void(const Expression&, bool)> flatten = [&](const Expression& e, bool up) {
        if (const auto* m = as(e, "mul")) {
            flatten(*m->args()[0], up);
            flatten(*m->args()[1], up);
        } else if (const auto* d = as(e, "div")) {
            flatten(*d->args()[0], up);
            flatten(*d->args()[1], !up);
        } else if (const auto* n = as(e, "neg")) {
            sign = -sign;
            flatten(*n->args()[0], up);
        } else {
            factors.emplace_back(e.clone(), up);
        }
    };
    flatten(g, true);
    ExprPtr a = b::num(sign), bb = b::num(1);
    for (auto& f : factors) {
        const bool hx = core::contains_variable(*f.first, x), hy = core::contains_variable(*f.first, y);
        if (hx && hy) return false;
        ExprPtr& side = hy ? bb : a;
        side = f.second ? b::mul(std::move(side), std::move(f.first)) : b::div(std::move(side), std::move(f.first));
    }
    A = core::simplify(*a);
    B = core::simplify(*bb);
    return core::contains_variable(*B, y);
}

std::optional<OdeSolution> separable(const Ode& ode, const Expression& g, StepLog* log) {
    ExprPtr A, B;
    if (!split(g, ode.independent, ode.dependent, A, B)) return std::nullopt;
    try {
        ExprPtr G = calculus::antiderivative(*b::div(b::num(1), B->clone()), ode.dependent);   // ∫ dy / B(y)
        ExprPtr H = calculus::antiderivative(*A, ode.independent);                            // ∫ A(x) dx
        Attempt steps(log);
        const std::string &x = ode.independent, &y = ode.dependent;
        const bool sum = as(*A, "add") || as(*A, "sub");
        steps.add("Separate the variables",
                  tex(*core::simplify(*b::div(b::num(1), B->clone()))) + " \\, d" + y + " = " +
                      (sum ? "\\left(" + tex(*A) + "\\right)" : tex(*A)) + " \\, d" + x,
                  "everything with $" + y + "$ on the left, everything with $" + x + "$ on the right");
        steps.add("Integrate both sides", tex_eq(*G, *b::add(H->clone(), b::var(constant_name(1)))));
        OdeSolution s = from_relation(ode, std::move(G), b::add(std::move(H), b::var(constant_name(1))), g,
                                      "exact: separable");
        if (s.form == Form::Explicit) steps.add("Solve for $" + y + "$", tex_answer(s));
        // Constant solutions y = r where B(r) = 0 are lost by dividing by B.
        try {
            solve::SolveOptions o;
            o.variables = {ode.dependent};
            const auto roots = solve::solve(std::vector<solve::Equation>{{solve::ExprRef(B->clone()), solve::ExprRef(b::num(0))}}, o);
            if (roots.kind == solve::Kind::Finite && !roots.points.empty()) {
                std::string list;
                for (const auto& point : roots.points) {
                    const auto& v = point.values.at(ode.dependent);
                    list += (list.empty() ? "" : ", ") + ode.dependent + " = " +
                            (v.is_exact() ? core::pretty(*v.exact) : utils::format_number(v.numeric));
                }
                s.notes.push_back("also the constant solution" + std::string(roots.points.size() > 1 ? "s " : " ") + list +
                                  ", which dividing by " + core::pretty(*B) + " loses");
            }
        } catch (const std::exception&) {
        }
        return steps.keep(std::move(s));
    } catch (const std::invalid_argument&) {
        return std::nullopt;
    }
}

std::optional<OdeSolution> exact(const Ode& ode, const Expression& g, StepLog* log) {
    const std::string& x = ode.independent;
    const std::string& y = ode.dependent;
    // M + N y' = 0
    const ExprPtr f = ode.residual();
    const ExprPtr N = calculus::differentiate(*f, primed(y, 1));
    const ExprPtr M = core::simplify(*substitute(*f, primed(y, 1), core::Constant(0)));
    if (core::contains_variable(*N, primed(y, 1))) return std::nullopt;   // not of the form M + N y' = 0
    const ExprPtr closed = core::simplify(*b::sub(calculus::differentiate(*M, y), calculus::differentiate(*N, x)));
    if (!is_literal(*closed, 0)) {
        for (int i = 0; i < 6; ++i) {   // not obviously 0: check at sample points
            try {
                if (std::fabs(core::evaluate_real(*closed, sample_env({x, y}, i))) > 1e-9) return std::nullopt;
            } catch (const std::exception&) {
            }
        }
    }
    try {
        const ExprPtr Phi1 = calculus::antiderivative(*M, x);
        const ExprPtr hprime = core::combine_like_terms(*b::sub(N->clone(), calculus::differentiate(*Phi1, y)));
        if (core::contains_variable(*hprime, x)) return std::nullopt;
        const ExprPtr h = is_literal(*hprime, 0) ? b::num(0) : calculus::antiderivative(*hprime, y);
        Attempt steps(log);
        const ExprPtr Phi = core::simplify(*b::add(Phi1->clone(), h->clone()));
        steps.add("Check that the equation is exact",
                  "\\frac{\\partial M}{\\partial " + y + "} = \\frac{\\partial N}{\\partial " + x + "} = " +
                      tex(*calculus::differentiate(*M, y)),
                  "it reads $M + N \\frac{d" + y + "}{d" + x + "} = 0$, with $M = " + tex(*M) + "$ and $N = " + tex(*N) + "$");
        steps.add("Find the potential", "F = " + tex(*Phi),
                  "$\\frac{\\partial F}{\\partial " + x + "} = M$ and $\\frac{\\partial F}{\\partial " + y + "} = N$");
        steps.add("Set it equal to a constant", tex_eq(*Phi, *b::var(constant_name(1))), "$F$ doesn't change along a solution");
        OdeSolution s = from_relation(ode, Phi->clone(), b::var(constant_name(1)), g, "exact: exact equation, potential function");
        if (s.form == Form::Explicit) steps.add("Solve for $" + y + "$", tex_answer(s));
        return steps.keep(std::move(s));
    } catch (const std::invalid_argument&) {
        return std::nullopt;
    }
}

// ---- linear, constant coefficients -------------------------------------------------------------------------------

// Complex rationals, for e^{(a + ib)x}.
struct CQ {
    BigRational re, im;
    CQ operator+(const CQ& o) const { return {re + o.re, im + o.im}; }
    CQ operator-(const CQ& o) const { return {re - o.re, im - o.im}; }
    CQ operator*(const CQ& o) const { return {re * o.re - im * o.im, re * o.im + im * o.re}; }
    CQ operator/(const CQ& o) const {
        const BigRational d = o.re * o.re + o.im * o.im;
        return {(re * o.re + im * o.im) / d, (im * o.re - re * o.im) / d};
    }
    bool zero() const { return re.sign() == 0 && im.sign() == 0; }
};

CQ evaluate_at(const RationalPolynomial& p, const CQ& z) {
    CQ acc{BigRational(0), BigRational(0)};
    for (std::size_t i = p.coefficients().size(); i-- > 0;) acc = acc * z + CQ{p.coefficients()[i], BigRational(0)};
    return acc;
}

ExprPtr square_root(const BigRational& k) { return algebra::sqrt_expression(k); }

// x^j e^{r x}, with the trivial parts left out.
ExprPtr mode(unsigned j, const Expression& rate, const std::string& x, ExprPtr trig = nullptr) {
    ExprPtr out = j == 0 ? nullptr : (j == 1 ? b::var(x) : b::pow(b::var(x), b::num(j)));
    const ExprPtr r = core::simplify(rate);
    if (!is_literal(*r, 0)) {
        ExprPtr e = b::exp(core::simplify(*b::mul(r->clone(), b::var(x))));
        out = out ? b::mul(std::move(out), std::move(e)) : std::move(e);
    }
    if (trig) out = out ? b::mul(std::move(out), std::move(trig)) : std::move(trig);
    return out ? std::move(out) : b::num(1);
}

ExprPtr trig(const char* f, const Expression& freq, const std::string& x) {
    ExprPtr arg = core::simplify(*b::mul(freq.clone(), b::var(x)));
    return std::string(f) == "cos" ? b::cos(std::move(arg)) : b::sin(std::move(arg));
}

// The real solutions e^{rx}, x^k e^{rx}, e^{ax} cos/sin(bx) for the roots of P, exactly where the factors of P over ℚ
// have degree at most 2.
std::vector<ExprPtr> homogeneous_basis(const RationalPolynomial& P, const std::string& x, std::vector<std::string>& notes) {
    std::vector<ExprPtr> basis;
    for (const auto& factor : algebra::factor_rational(P).factors) {
        const RationalPolynomial g = factor.first.monic();
        const unsigned m = factor.second;
        if (g.degree() == 1) {
            const ExprPtr r = algebra::to_expression(-g.coefficient(0));
            for (unsigned j = 0; j < m; ++j) basis.push_back(mode(j, *r, x));
        } else if (g.degree() == 2) {
            const BigRational p = g.coefficient(1), q = g.coefficient(0);
            const BigRational disc = p * p / BigRational(4) - q;   // roots -p/2 ± sqrt(disc)
            const ExprPtr alpha = algebra::to_expression(-p / BigRational(2));
            for (unsigned j = 0; j < m; ++j) {
                if (disc.sign() < 0) {
                    const ExprPtr beta = square_root(-disc);
                    basis.push_back(mode(j, *alpha, x, trig("cos", *beta, x)));
                    basis.push_back(mode(j, *alpha, x, trig("sin", *beta, x)));
                } else {
                    const ExprPtr d = square_root(disc);
                    basis.push_back(mode(j, *b::add(alpha->clone(), d->clone()), x));
                    basis.push_back(mode(j, *b::sub(alpha->clone(), d->clone()), x));
                }
            }
        } else {   // degree 3 or more: numerical roots of this factor
            std::vector<double> c;
            for (const auto& k : g.coefficients()) c.push_back(k.to_double());
            for (const auto& root : algebra::complex_roots(algebra::Polynomial<double>(c))) {
                if (root.value.imag() < 0) continue;   // one of each conjugate pair
                for (unsigned j = 0; j < m * root.multiplicity; ++j) {
                    if (root.value.imag() == 0) {
                        basis.push_back(mode(j, *b::num(root.value.real()), x));
                    } else {
                        basis.push_back(mode(j, *b::num(root.value.real()), x, trig("cos", *b::num(root.value.imag()), x)));
                        basis.push_back(mode(j, *b::num(root.value.real()), x, trig("sin", *b::num(root.value.imag()), x)));
                    }
                }
            }
            notes.push_back("the characteristic factor " + core::pretty(*algebra::to_expression(g, "r")) +
                            " has roots found numerically");
        }
    }
    return basis;
}

// The forcing r(x) as groups e^{ax} (Pc(x) cos bx + Ps(x) sin bx), with rational a, b ≥ 0 and polynomials Pc, Ps.
struct Group {
    BigRational a, bfreq;
    std::vector<BigRational> cos_part, sin_part;   // polynomial coefficients, lowest degree first
};

void add_into(std::vector<BigRational>& into, const RationalPolynomial& p, const BigRational& scale) {
    if (into.size() < p.coefficients().size()) into.resize(p.coefficients().size(), BigRational(0));
    for (std::size_t i = 0; i < p.coefficients().size(); ++i) into[i] = into[i] + p.coefficients()[i] * scale;
}

// The rational slope of an argument a*x (no intercept), or nothing.
std::optional<BigRational> rate_of(const Expression& argument, const std::string& x) {
    try {
        const ExprPtr a = calculus::differentiate(argument, x);
        if (core::contains_variable(*a, x)) return std::nullopt;
        const BigRational r = algebra::exact_value(*a);
        const ExprPtr rest = core::simplify(*b::sub(argument.clone(), b::mul(a->clone(), b::var(x))));
        if (!is_literal(*rest, 0)) return std::nullopt;
        return r;
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

bool decompose(const Expression& r, const std::string& x, std::vector<Group>& groups) {
    std::vector<std::pair<const Expression*, int>> terms;
    std::function<void(const Expression&, int)> split_sum = [&](const Expression& e, int sign) {
        if (const auto* a = as(e, "add")) {
            split_sum(*a->args()[0], sign);
            split_sum(*a->args()[1], sign);
        } else if (const auto* a = as(e, "sub")) {
            split_sum(*a->args()[0], sign);
            split_sum(*a->args()[1], -sign);
        } else if (const auto* a = as(e, "neg")) {
            split_sum(*a->args()[0], -sign);
        } else {
            terms.emplace_back(&e, sign);
        }
    };
    split_sum(r, 1);
    for (const auto& t : terms) {
        BigRational a(0), freq(0), sign(t.second);
        int trig_kind = 0;   // 0 none, 1 cos, 2 sin
        bool has_exp = false;
        std::vector<ExprPtr> rest;
        bool ok = true;
        std::function<void(const Expression&, bool)> walk = [&](const Expression& e, bool up) {
            if (const auto* m = as(e, "mul")) {
                walk(*m->args()[0], up);
                walk(*m->args()[1], up);
                return;
            }
            if (const auto* n = as(e, "neg")) {
                sign = -sign;
                walk(*n->args()[0], up);
                return;
            }
            const auto* f = dynamic_cast<const core::Apply*>(&e);
            const std::string name = f ? f->op().name() : "";
            if (up && (name == "exp" || name == "sin" || name == "cos")) {
                auto rate = rate_of(*f->args()[0], x);
                if (!rate) { ok = false; return; }
                if (name == "exp") {
                    if (has_exp) { ok = false; return; }
                    has_exp = true;
                    a = *rate;
                } else {
                    if (trig_kind) { ok = false; return; }
                    trig_kind = name == "cos" ? 1 : 2;
                    freq = *rate;
                    if (freq.sign() < 0) {
                        freq = -freq;
                        if (trig_kind == 2) sign = -sign;   // sin(-bx) = -sin(bx)
                    }
                }
                return;
            }
            rest.push_back(up ? e.clone() : b::div(b::num(1), e.clone()));
        };
        walk(*t.first, true);
        if (!ok) return false;
        ExprPtr product = b::num(1);
        for (auto& f : rest) product = b::mul(std::move(product), std::move(f));
        RationalPolynomial poly;
        try {
            poly = algebra::to_rational_polynomial(*product, x);
        } catch (const std::invalid_argument&) {
            return false;
        }
        if (trig_kind && freq.sign() == 0) trig_kind = trig_kind == 1 ? 0 : -1;   // cos(0) = 1, sin(0) = 0
        if (trig_kind == -1) continue;
        Group* g = nullptr;
        for (auto& existing : groups)
            if (existing.a == a && existing.bfreq == freq) g = &existing;
        if (!g) {
            groups.push_back({a, freq, {}, {}});
            g = &groups.back();
        }
        add_into(trig_kind == 2 ? g->sin_part : g->cos_part, poly, sign);
    }
    return true;
}

// A particular solution of P(D) y = e^{ax}(Pc cos bx + Ps sin bx): with μ = a + ib, find a polynomial u with
// P(D)(e^{μx} u) = e^{μx} (Pc − i Ps), then y = Re(e^{μx} u). P(D)(e^{μx} u) = e^{μx} Σ P^(k)(μ)/k! u^(k); if μ is
// a root of multiplicity s, u = x^s w, and w is found from the top coefficient down.
ExprPtr particular(const RationalPolynomial& P, const Group& g, const std::string& x, unsigned& resonance) {
    const CQ mu{g.a, g.bfreq};
    const std::size_t n = static_cast<std::size_t>(P.degree());
    std::vector<CQ> c(n + 1);
    RationalPolynomial d = P;
    BigRational factorial(1);
    for (std::size_t k = 0; k <= n; ++k) {
        if (k > 0) {
            d = d.derivative();
            factorial = factorial * BigRational(static_cast<long long>(k));
        }
        c[k] = evaluate_at(d, mu) / CQ{factorial, BigRational(0)};
    }
    std::size_t s = 0;
    while (s <= n && c[s].zero()) ++s;
    resonance = static_cast<unsigned>(s);

    const std::size_t len = std::max(g.cos_part.size(), g.sin_part.size());
    std::vector<CQ> T(len, CQ{BigRational(0), BigRational(0)});
    for (std::size_t i = 0; i < g.cos_part.size(); ++i) T[i].re = g.cos_part[i];
    for (std::size_t i = 0; i < g.sin_part.size(); ++i) T[i].im = -g.sin_part[i];
    while (!T.empty() && T.back().zero()) T.pop_back();
    if (T.empty()) return nullptr;
    const std::size_t deg = T.size() - 1;

    // image[j] = Σ_k c_k D^k x^(s+j), a polynomial of degree j.
    auto image = [&](std::size_t j) {
        std::vector<CQ> out(j + 1, CQ{BigRational(0), BigRational(0)});
        const std::size_t m = s + j;
        for (std::size_t k = s; k <= std::min(n, m); ++k) {
            BigRational falling(1);   // m! / (m - k)!
            for (std::size_t i = 0; i < k; ++i) falling = falling * BigRational(static_cast<long long>(m - i));
            const std::size_t power = m - k;
            if (power <= j) out[power] = out[power] + c[k] * CQ{falling, BigRational(0)};
        }
        return out;
    };
    std::vector<CQ> w(deg + 1, CQ{BigRational(0), BigRational(0)}), residual = T;
    for (std::size_t j = deg + 1; j-- > 0;) {
        const auto img = image(j);
        w[j] = residual[j] / img[j];
        for (std::size_t i = 0; i <= j; ++i) residual[i] = residual[i] - w[j] * img[i];
    }
    // u = x^s w; y = e^{ax} (Re u cos bx − Im u sin bx)
    std::vector<BigRational> re(s + deg + 1, BigRational(0)), im(s + deg + 1, BigRational(0));
    for (std::size_t j = 0; j <= deg; ++j) {
        re[s + j] = w[j].re;
        im[s + j] = w[j].im;
    }
    const ExprPtr rate = algebra::to_expression(g.a);
    const ExprPtr freq = algebra::to_expression(g.bfreq);
    // polynomial * e^{ax} * cos(bx), the polynomial first as it is usually written
    auto term = [&](const std::vector<BigRational>& poly, const char* f) -> ExprPtr {
        const RationalPolynomial q(poly);
        if (q.is_zero()) return nullptr;
        ExprPtr wave = mode(0, *rate, x, f ? trig(f, *freq, x) : nullptr);
        return is_literal(*wave, 1) ? algebra::to_expression(q, x) : b::mul(algebra::to_expression(q, x), std::move(wave));
    };
    ExprPtr out = term(re, g.bfreq.sign() == 0 ? nullptr : "cos");
    if (g.bfreq.sign() != 0)
        if (ExprPtr s_term = term(im, "sin")) out = out ? b::sub(std::move(out), std::move(s_term)) : b::neg(std::move(s_term));
    return out;
}

std::optional<OdeSolution> constant_coefficients(const Ode& ode, StepLog* log) {
    if (!ode.linear) return std::nullopt;
    const std::string& x = ode.independent;
    const ExprPtr f = ode.residual();
    std::vector<BigRational> a;
    for (unsigned k = 0; k <= ode.order; ++k) {
        const ExprPtr ak = calculus::differentiate(*f, primed(ode.dependent, k));
        if (!core::free_variables(*ak).empty()) return std::nullopt;   // depends on x, or a parameter
        try {
            a.push_back(algebra::exact_value(*ak));
        } catch (const std::invalid_argument&) {
            return std::nullopt;   // pi, sqrt(2): not handled exactly
        }
    }
    const RationalPolynomial P(a);
    ExprPtr forcing = f->clone();
    for (unsigned k = 0; k <= ode.order; ++k) forcing = substitute(*forcing, primed(ode.dependent, k), core::Constant(0));
    forcing = core::simplify(*b::neg(std::move(forcing)));   // P(D) y = r

    OdeSolution s = blank(ode, "exact: linear, constant coefficients");
    Attempt steps(log);
    steps.add("Write the characteristic equation", tex_eq(*algebra::to_expression(P, "r"), *b::num(0)),
              "try $" + ode.dependent + " = e^{r" + x + "}$ in the equation with zero on the right");
    if (log) {
        StepLog::Group group(log, "Find its roots");
        try {
            solve::SolveOptions o;
            o.variables = {"r"};
            o.steps = log;
            const auto roots = solve::solve(std::vector<solve::Equation>{{ExprRef(algebra::to_expression(P, "r")), ExprRef(b::num(0))}}, o);
            group.result(roots.kind == solve::Kind::None ? "\\text{complex roots only}" : roots.toLatex());
        } catch (const std::exception&) {
        }
    }
    const auto basis = homogeneous_basis(P, x, s.notes);
    ExprPtr Y;
    for (std::size_t i = 0; i < basis.size(); ++i) {
        s.constants.push_back(constant_name(static_cast<unsigned>(i + 1)));
        ExprPtr term = b::mul(b::var(s.constants.back()), basis[i]->clone());
        Y = Y ? b::add(std::move(Y), std::move(term)) : std::move(term);
    }
    steps.add("Write the homogeneous solution", ode.dependent + "_{h} = " + tex(*tidy(*Y)),
              "a real root $r$ gives $e^{r" + x + "}$, a complex pair $a \\pm bi$ gives $e^{a" + x + "}\\cos b" + x + "$ and $e^{a" + x +
                  "}\\sin b" + x + "$, and each repetition brings another factor $" + x + "$");
    if (!is_literal(*forcing, 0)) {
        std::vector<Group> groups;
        if (!decompose(*forcing, x, groups)) return std::nullopt;
        ExprPtr Yp;
        bool resonant = false;
        for (const auto& g : groups) {
            unsigned res = 0;
            if (ExprPtr yp = particular(P, g, x, res)) {
                Yp = Yp ? b::add(std::move(Yp), yp->clone()) : yp->clone();
                Y = b::add(std::move(Y), std::move(yp));
            }
            resonant = resonant || res > 0;
        }
        if (Yp)
            steps.add("Find a particular solution", ode.dependent + "_{p} = " + tex(*tidy(*Yp)),
                      "undetermined coefficients: the same kind of function as $" + tex(*forcing) + "$" +
                          (resonant ? ", times a power of $" + x + "$ because that already solves the homogeneous equation" : ""));
        s.method += "; undetermined coefficients" + std::string(resonant ? " (with resonance)" : "");
    }
    ExprPtr t = tidy(*Y);
    s.verified = verify_explicit(ode, *t, s.constants);
    s.branches.push_back(ExprRef(std::move(t)));
    if (!is_literal(*forcing, 0)) steps.add("Add them", tex_answer(s));
    return steps.keep(std::move(s));
}

// ---- conditions -----------------------------------------------------------------------------------------------------

// The value of the k-th derivative of Y at a point.
ExprPtr derivative_at(const Expression& Y, const Ode& ode, unsigned k, const Expression& at) {
    ExprPtr d = Y.clone();
    for (unsigned i = 0; i < k; ++i) d = calculus::differentiate(*d, ode.independent);
    return core::simplify(*substitute(*d, ode.independent, at));
}

double numeric_or_nan(const Expression& e) {
    try {
        return core::evaluate_real(e);
    } catch (const std::exception&) {
        return std::nan("");
    }
}

// Constants from conditions that are linear in them: Gaussian elimination on expressions.
std::optional<std::vector<ExprPtr>> linear_constants(const Expression& Y, const Problem& p, const std::vector<std::string>& Cs) {
    const std::size_t n = Cs.size();
    if (p.conditions.size() != n) return std::nullopt;
    std::vector<std::vector<ExprPtr>> A(n);
    std::vector<ExprPtr> rhs(n);
    for (std::size_t i = 0; i < n; ++i) {
        const auto& c = p.conditions[i];
        ExprPtr value = derivative_at(Y, p.ode, c.derivative, *c.at);
        ExprPtr rest = value->clone();
        for (const auto& C : Cs) rest = substitute(*rest, C, core::Constant(0));
        for (const auto& C : Cs) {
            ExprPtr coeff = calculus::differentiate(*value, C);
            if (core::free_variables(*coeff).size() && std::any_of(Cs.begin(), Cs.end(), [&](const std::string& k) { return core::contains_variable(*coeff, k); }))
                return std::nullopt;   // not linear in the constants
            A[i].push_back(std::move(coeff));
        }
        rhs[i] = core::simplify(*b::sub(c.value->clone(), core::simplify(*rest)));
    }
    for (std::size_t col = 0; col < n; ++col) {   // forward elimination, pivoting on a nonzero entry
        std::size_t pivot = n;
        for (std::size_t r = col; r < n && pivot == n; ++r) {
            const double v = numeric_or_nan(*A[r][col]);
            if (!is_literal(*A[r][col], 0) && (std::isnan(v) || std::fabs(v) > 1e-12)) pivot = r;
        }
        if (pivot == n) return std::nullopt;
        std::swap(A[pivot], A[col]);
        std::swap(rhs[pivot], rhs[col]);
        for (std::size_t r = col + 1; r < n; ++r) {
            if (is_literal(*A[r][col], 0)) continue;
            const ExprPtr factor = core::simplify(*b::div(A[r][col]->clone(), A[col][col]->clone()));
            for (std::size_t k = col; k < n; ++k)
                A[r][k] = core::simplify(*b::sub(A[r][k]->clone(), b::mul(factor->clone(), A[col][k]->clone())));
            rhs[r] = core::simplify(*b::sub(rhs[r]->clone(), b::mul(factor->clone(), rhs[col]->clone())));
        }
    }
    std::vector<ExprPtr> C(n);
    for (std::size_t r = n; r-- > 0;) {
        ExprPtr acc = rhs[r]->clone();
        for (std::size_t k = r + 1; k < n; ++k) acc = b::sub(std::move(acc), b::mul(A[r][k]->clone(), C[k]->clone()));
        C[r] = core::combine_like_terms(*b::div(std::move(acc), A[r][r]->clone()));
    }
    return C;
}

// Fix the constants of a general solution with the problem's conditions.
OdeSolution fit(const OdeSolution& general, const Problem& p) {
    OdeSolution s = general;
    s.constants.clear();
    s.branches.clear();
    const std::string C1 = constant_name(1);
    if (general.form == Form::Implicit) {   // C from y(x0) = y0
        if (p.conditions.size() != 1 || p.conditions[0].derivative != 0)
            throw std::invalid_argument("an implicit solution takes one condition y(x0) = y0");
        const auto* rel = dynamic_cast<const core::Apply*>(general.relation.get());
        ExprPtr at = substitute(*substitute(*rel->args()[0], p.ode.independent, *p.conditions[0].at), p.ode.dependent,
                                *p.conditions[0].value);
        ExprPtr at_r = substitute(*substitute(*rel->args()[1], p.ode.independent, *p.conditions[0].at), p.ode.dependent,
                                  *p.conditions[0].value);
        solve::SolveOptions o;
        o.variables = {C1};
        const auto Cs = solve::solve(std::vector<solve::Equation>{{solve::ExprRef(std::move(at)), solve::ExprRef(std::move(at_r))}}, o);
        if (Cs.kind != solve::Kind::Finite || Cs.points.size() != 1 || !Cs.points[0].values.at(C1).is_exact())
            throw std::invalid_argument("the condition doesn't fix the constant");
        s.relation = ExprRef(core::simplify(*substitute(*general.relation, C1, *Cs.points[0].values.at(C1).exact)));
        return s;
    }
    for (const auto& branch : general.branches) {
        if (auto C = linear_constants(*branch, p, general.constants)) {
            ExprPtr Y = branch->clone();
            for (std::size_t i = 0; i < C->size(); ++i) Y = substitute(*Y, general.constants[i], *(*C)[i]);
            ExprPtr t = tidy(*Y);
            s.verified = verify_explicit(p.ode, *t, {});
            // The condition must hold for this branch (a ± branch can't always meet it).
            bool meets = true;
            for (const auto& c : p.conditions) {
                const double want = numeric_or_nan(*c.value), got = numeric_or_nan(*derivative_at(*t, p.ode, c.derivative, *c.at));
                if (std::isnan(want) || std::isnan(got) || std::fabs(want - got) > 1e-9 * (1 + std::fabs(want))) meets = false;
            }
            if (meets) s.branches.push_back(ExprRef(std::move(t)));
            continue;
        }
        if (p.conditions.size() != 1 || general.constants.size() != 1) continue;
        // One constant, entering nonlinearly: solve for it.
        const auto& c = p.conditions[0];
        try {
            solve::SolveOptions o;
            o.variables = {C1};
            const auto Cs = solve::solve(std::vector<solve::Equation>{{solve::ExprRef(derivative_at(*branch, p.ode, c.derivative, *c.at)),
                                                                       solve::ExprRef(c.value->clone())}},
                                         o);
            if (Cs.kind != solve::Kind::Finite) continue;
            for (const auto& point : Cs.points)
                if (point.values.at(C1).is_exact())
                    s.branches.push_back(ExprRef(tidy(*substitute(*branch, C1, *point.values.at(C1).exact))));
        } catch (const std::exception&) {
        }
    }
    if (s.branches.empty()) throw std::invalid_argument("no solution of this form meets the conditions");
    s.verified = true;
    for (const auto& br : s.branches) s.verified = s.verified && verify_explicit(p.ode, *br, {});
    return s;
}

OdeSolution numerically(const Problem& p, const OdeOptions& options) {
    if (!p.is_initial_value_problem()) {
        std::string needed;
        for (unsigned k = 0; k < p.ode.order; ++k) needed += (k ? ", " : "") + primed(p.ode.dependent, k);
        throw std::invalid_argument("no exact method applies to " + p.ode.toString() + ", and a numerical solution needs " +
                                    needed + " at one point");
    }
    const double x0 = core::evaluate_real(*p.conditions[0].at);
    linalg::Vector Y0(p.ode.order);
    for (const auto& c : p.conditions) Y0[c.derivative] = core::evaluate_real(*c.value);
    const double end = std::isnan(options.numeric_end) ? x0 + 10 : options.numeric_end;
    OdeSolution s = blank(p.ode, "numerical: Dormand-Prince RK45");
    s.form = Form::Numeric;
    s.trajectory = numerics::dormand_prince(p.ode.system(), x0, Y0, end, options.tolerances);
    s.notes.push_back("no exact method applied; integrated from " + p.ode.independent + " = " + core::pretty(*p.conditions[0].at) +
                      " to " + utils::format_number(end) + " with relative tolerance " + utils::format_number(options.tolerances.rtol));
    return s;
}

} // namespace

namespace detail {
// var from lhs = rhs, when the equation solver can isolate it. Where the answer depends on cases, the generic one
// (the case that holds at sample values of the other letters) is taken.
std::optional<std::vector<core::ExprPtr>> isolate(const core::Expression& relation_lhs, const core::Expression& relation_rhs,
                                                  const std::string& var) {
    try {
        solve::SolveOptions o;
        o.variables = {var};
        const solve::SolutionSet all = solve::solve(
            std::vector<solve::Equation>{{solve::ExprRef(relation_lhs.clone()), solve::ExprRef(relation_rhs.clone())}}, o);
        const solve::SolutionSet* s = &all;
        if (all.kind == solve::Kind::Cases) {
            s = nullptr;
            for (const auto& br : all.cases) {
                const auto vars = core::free_variables(*br.condition);
                const std::vector<std::string> names(vars.begin(), vars.end());
                core::Environment<core::Value> env;
                const auto denv = sample_env(names, 1);
                for (const auto& n : names) env.bind(n, core::Value::real(denv.lookup(n)));
                if (core::evaluate_value(*br.condition, env).as_bool()) {
                    s = br.answer.get();
                    break;
                }
            }
            if (!s) return std::nullopt;
        }
        if (s->kind != solve::Kind::Finite || s->points.empty() || !s->integers.empty()) return std::nullopt;
        std::vector<core::ExprPtr> out;
        for (const auto& p : s->points) {
            const auto& v = p.values.at(var);
            if (!v.is_exact()) return std::nullopt;
            out.push_back(v.exact->clone());
        }
        return out;
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

} // namespace detail

namespace {
OdeSolution solve_ode_unchecked(const Problem& problem, const OdeOptions& options);
} // namespace

OdeSolution solve_ode(const Problem& problem, const OdeOptions& options) {
    OdeSolution s = solve_ode_unchecked(problem, options);
    // A first-order initial value problem: say whether the answer is the only one (Picard–Lindelöf), or may not be.
    if (problem.ode.order == 1 && problem.conditions.size() == 1 && problem.conditions[0].derivative == 0) {
        try {
            const ExistenceReport r = existence_uniqueness(problem);
            if (options.steps) {
                const char* title = r.verdict == Verdict::Unique ? "The solution is unique"
                                    : r.verdict == Verdict::Exists ? "A solution exists, perhaps not the only one"
                                                                   : "Existence and uniqueness are not guaranteed";
                options.steps->add(title, "", r.reason);
            }
            if (r.verdict == Verdict::Exists)
                s.notes.push_back("the solution may not be unique: " + r.reason);
            if (r.verdict == Verdict::Unknown) s.notes.push_back("no existence theorem applies: " + r.reason);
        } catch (const std::exception&) {   // not solved for y', or conditions not at numbers: nothing to say
        }
    }
    return s;
}

namespace {
OdeSolution solve_ode_unchecked(const Problem& problem, const OdeOptions& options) {
    const Ode& ode = problem.ode;
    StepLog* log = options.steps;
    StepLog::Checkpoint start{};
    if (log) start = log->checkpoint();
    auto check = [&](const OdeSolution& s) {
        if (log && s.verified) log->add("Check by substitution", "", "the solution satisfies the equation");
    };
    auto integrate = [&] {
        OdeSolution s = numerically(problem, options);
        if (log)
            log->add("Integrate numerically", "", "no exact method applies; the Dormand-Prince method (Runge-Kutta, order 5) "
                                                  "follows the solution from the conditions, choosing its own step size");
        return s;
    };
    std::optional<OdeSolution> general;
    if (ode.order == 1) {
        ExprPtr g;
        try {
            g = ode.highest_derivative();
        } catch (const std::invalid_argument&) {
        }
        if (g) {
            general = linear_first_order(ode, *g, log);
            if (!general) general = separable(ode, *g, log);
            if (!general) general = exact(ode, *g, log);
        }
    }
    if (!general) general = constant_coefficients(ode, log);

    if (general) {
        if (problem.conditions.empty()) {
            check(*general);
            return *general;
        }
        try {
            OdeSolution s = fit(*general, problem);
            if (log) log->add("Find the constants from the conditions", tex_answer(s));
            check(s);
            return s;
        } catch (const std::invalid_argument& e) {
            if (!options.allow_numeric || !problem.is_initial_value_problem()) throw;
            if (log) log->rollback(start);
            OdeSolution s = integrate();
            s.notes.push_back(std::string("the exact general solution couldn't be fitted to the conditions: ") + e.what());
            return s;
        }
    }
    if (!options.allow_numeric) throw std::invalid_argument("no exact method applies to " + ode.toString());
    return integrate();
}
} // namespace

OdeSolution solve_ode(const std::string& text, const OdeOptions& options) {
    return solve_ode(parse_problem(text, options.reading), options);
}

} // namespace diffeq
} // namespace cppmath
