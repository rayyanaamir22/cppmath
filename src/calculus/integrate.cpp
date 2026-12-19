/**
 * @file integrate.cpp
 * @brief Symbolic antiderivatives: linearity, a table, partial fractions, substitution and integration by parts.
 */
#include "cppmath/calculus/integrate.hpp"
#include "cppmath/algebra/expression.hpp"
#include "cppmath/algebra/factor_rational.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Match.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Rational.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/Variable.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include <algorithm>
#include <memory>
#include <optional>
#include <cmath>
#include <stdexcept>

namespace cppmath {
namespace calculus {

namespace {
using algebra::RationalPolynomial;
using core::Expression;
using core::ExprPtr;
using number_theory::BigInteger;
using number_theory::BigRational;
namespace b = core::build;

// No rule applies; the message names the integrand.
struct NoRule : std::invalid_argument {
    using std::invalid_argument::invalid_argument;
};

ExprPtr integrate(const Expression& f, const std::string& x, int depth);

// ---- steps ----------------------------------------------------------------------------------------------------------
// The integrator's strategies call each other recursively, through five functions; rather than thread a parameter
// through all of them, antiderivative() points this at the caller's log for the duration of the call (and resets it,
// also on an exception). Null when no steps are wanted.
thread_local core::StepLog* steps_log = nullptr;
thread_local bool in_sum = false;   // terms of a sum already under a "term by term" step

// "\int f \, dx", with a sum in brackets.
std::string tex_integral(const Expression& f, const std::string& x) {
    const auto* top = dynamic_cast<const core::Apply*>(&f);
    const bool sum = top && (top->op().name() == "add" || top->op().name() == "sub");
    const std::string body = core::step_latex(f);
    return "\\int " + (sum ? "\\left(" + body + "\\right)" : body) + " \\, d" + x;
}
// The tidier of simplify's form and the one with like terms gathered (3 x^3 / 3 is x^3).
std::string tex_tidy(const Expression& F) {
    ExprPtr plain = core::simplify(F);
    ExprPtr gathered = core::combine_like_terms(F);
    return core::step_latex(core::node_count(*gathered) < core::node_count(*plain) ? *gathered : *plain);
}
std::string tex_result(const Expression& f, const std::string& x, const Expression& F) {
    return tex_integral(f, x) + " = " + tex_tidy(F);
}

// A failed attempt (one substitution among several) leaves no steps.
struct Attempt {
    std::optional<core::StepLog::Checkpoint> mark;
    bool kept = false;
    Attempt() {
        if (steps_log) mark = steps_log->checkpoint();
    }
    ~Attempt() {
        if (!kept && steps_log && mark) steps_log->rollback(*mark);
    }
};

const core::Apply* as(const Expression& e, const char* name) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    return a && a->op().name() == name ? a : nullptr;
}
bool has(const Expression& e, const std::string& x) { return core::contains_variable(e, x); }
bool is_literal(const Expression& e, double v) {
    auto* c = dynamic_cast<const core::Constant*>(&e);
    return c && c->value() == v;
}

// du/dx when u is linear in x (a nonzero constant), else nullptr.
ExprPtr linear_slope(const Expression& u, const std::string& x) {
    if (!has(u, x)) return nullptr;
    try {
        ExprPtr a = differentiate(u, x);
        if (has(*a, x) || is_literal(*a, 0)) return nullptr;
        return a;
    } catch (const std::invalid_argument&) {
        return nullptr;
    }
}

ExprPtr over(ExprPtr F, const Expression& a) { return is_literal(a, 1) ? std::move(F) : b::div(std::move(F), a.clone()); }

// ---- products as coefficient * factor^exponent ---------------------------------------------------------------------
// Used to pull constants out of products and to cancel u' in substitution: combine_like_terms doesn't cancel
// factors across a division, so (2 x cos(x^2)) / (2 x) needs this bookkeeping to become cos(x^2).

struct Product {
    core::Rational coefficient{1};
    std::vector<std::pair<ExprPtr, core::Rational>> factors;   // each distinct factor with its total exponent

    void add(const Expression& e, const core::Rational& exponent) {
        for (auto& f : factors)
            if (f.first->equals(e)) {
                f.second = f.second + exponent;
                return;
            }
        factors.emplace_back(e.clone(), exponent);
    }
};

bool exact_constant(const Expression& e, core::Rational& out) {
    if (!core::free_variables(e).empty()) return false;
    try {
        out = core::evaluate_exact(e);
        return true;
    } catch (const std::exception&) {
        return false;
    }
}

void gather(const Expression& e, const core::Rational& m, Product& p) {
    core::Rational value;
    const bool unit = m == core::Rational(1) || m == core::Rational(-1);
    if (unit && dynamic_cast<const core::Constant*>(&e) && exact_constant(e, value) && !(value == core::Rational(0))) {
        p.coefficient = m == core::Rational(1) ? p.coefficient * value : p.coefficient / value;
        return;
    }
    if (const auto* n = as(e, "neg"); n && unit) {
        p.coefficient = -p.coefficient;
        gather(*n->args()[0], m, p);
        return;
    }
    if (const auto* a = as(e, "mul")) {
        gather(*a->args()[0], m, p);
        gather(*a->args()[1], m, p);
        return;
    }
    if (const auto* a = as(e, "div")) {
        gather(*a->args()[0], m, p);
        gather(*a->args()[1], -m, p);
        return;
    }
    if (const auto* a = as(e, "pow"); a && exact_constant(*a->args()[1], value)) {
        p.add(*a->args()[0], m * value);
        return;
    }
    p.add(e, m);
}

ExprPtr power_of(const Expression& base, const core::Rational& k) {
    if (k == core::Rational(1)) return base.clone();
    ExprPtr exponent = k.is_integer() ? b::num(static_cast<double>(k.num()))
                                      : b::div(b::num(static_cast<double>(k.num())), b::num(static_cast<double>(k.den())));
    return b::pow(base.clone(), std::move(exponent));
}

ExprPtr rebuild(const core::Rational& coefficient, const std::vector<std::pair<ExprPtr, core::Rational>>& factors) {
    ExprPtr top, bottom;
    for (const auto& f : factors) {
        if (f.second == core::Rational(0)) continue;
        const bool up = core::Rational(0) < f.second;
        ExprPtr term = power_of(*f.first, up ? f.second : -f.second);
        ExprPtr& side = up ? top : bottom;
        side = side ? b::mul(std::move(side), std::move(term)) : std::move(term);
    }
    const core::Rational c = coefficient;
    ExprPtr out = top ? std::move(top) : b::num(1);
    if (!(c == core::Rational(1))) out = b::mul(algebra::to_expression(BigRational(BigInteger(c.num()), BigInteger(c.den()))),
                                                std::move(out));
    if (bottom) out = b::div(std::move(out), std::move(bottom));
    return core::simplify(*out);
}

// ---- 2. the table, for an argument linear in x ------------------------------------------------------------------

struct Pattern {
    ExprPtr integrand, result;
};
const std::vector<Pattern>& patterns() {
    static const std::vector<Pattern> table = [] {
        core::parse::Parser p;
        std::vector<Pattern> out;
        for (const auto& row : std::vector<std::pair<const char*, const char*>>{
                 {"1 / (1 + u^2)", "atan(u)"}, {"1 / sqrt(1 - u^2)", "asin(u)"}, {"1 / cos(u)^2", "tan(u)"}})
            out.push_back({p.parse(row.first), p.parse(row.second)});
        return out;
    }();
    return table;
}

ExprPtr table(const Expression& f, const std::string& x) {
    if (auto* v = dynamic_cast<const core::Variable*>(&f); v && v->name() == x)
        return b::div(b::pow(f.clone(), b::num(2)), b::num(2));
    auto* ap = dynamic_cast<const core::Apply*>(&f);
    if (!ap) return nullptr;
    const std::string& n = ap->op().name();

    if (ap->args().size() == 1 && (n == "exp" || n == "sin" || n == "cos" || n == "tan" || n == "sqrt" || n == "log" ||
                                   n == "sinh" || n == "cosh" || n == "abs")) {
        const Expression& u = *ap->args()[0];
        ExprPtr a = linear_slope(u, x);
        if (!a) return nullptr;
        ExprPtr F;
        if (n == "exp") F = b::exp(u.clone());
        else if (n == "sin") F = b::neg(b::cos(u.clone()));
        else if (n == "cos") F = b::sin(u.clone());
        else if (n == "tan") F = b::neg(b::log(b::abs(b::cos(u.clone()))));
        else if (n == "sinh") F = b::cosh(u.clone());
        else if (n == "cosh") F = b::sinh(u.clone());
        else if (n == "abs") F = b::div(b::mul(u.clone(), b::abs(u.clone())), b::num(2));   // u |u| / 2
        else if (n == "sqrt") F = b::mul(b::div(b::num(2), b::num(3)), b::pow(u.clone(), b::div(b::num(3), b::num(2))));
        else F = b::sub(b::mul(u.clone(), b::log(u.clone())), u.clone());   // log
        return over(std::move(F), *a);
    }
    if (n == "pow") {
        const Expression& base = *ap->args()[0];
        const Expression& exponent = *ap->args()[1];
        if (has(base, x) && !has(exponent, x)) {
            ExprPtr a = linear_slope(base, x);
            if (!a) return nullptr;
            ExprPtr n1 = core::simplify(*b::add(exponent.clone(), b::num(1)));
            if (is_literal(*n1, 0)) return over(b::log(b::abs(base.clone())), *a);
            double k;
            if (auto* c = dynamic_cast<const core::Constant*>(n1.get()); !c) {
                if (auto* ng = as(*n1, "neg"); ng && dynamic_cast<const core::Constant*>(ng->args()[0].get())) {
                    // u^(-k) / (-k) is written -1 / (k u^k), which reads better and which the solver can invert
                    k = static_cast<const core::Constant&>(*ng->args()[0]).value();
                    return b::neg(b::div(b::num(1), b::mul(b::mul(b::num(k), a->clone()),
                                                            k == 1 ? base.clone() : b::pow(base.clone(), b::num(k)))));
                }
            }
            core::Rational q;
            if (exact_constant(*n1, q) && !q.is_integer())   // 2/5 u^(5/2), not u^(5/2) / (5/2)
                return over(b::mul(core::simplify(*b::div(b::num(1), n1->clone())), b::pow(base.clone(), n1->clone())), *a);
            return b::div(b::pow(base.clone(), n1->clone()), b::mul(n1->clone(), a->clone()));
        }
        if (!has(base, x) && has(exponent, x)) {   // c^u = exp(u log c)
            ExprPtr a = linear_slope(exponent, x);
            if (!a) return nullptr;
            return b::div(f.clone(), b::mul(b::log(base.clone()), a->clone()));
        }
        return nullptr;
    }
    if (n == "div" && is_literal(*ap->args()[0], 1)) {
        if (ExprPtr a = linear_slope(*ap->args()[1], x)) return over(b::log(b::abs(ap->args()[1]->clone())), *a);
    }
    const core::SlotTest slot = [&x](const std::string&, const Expression& e) { return has(e, x); };
    for (const auto& p : patterns())
        if (auto bound = core::match(*p.integrand, f, slot)) {
            ExprPtr a = linear_slope(*bound->at("u"), x);
            if (a) return over(core::instantiate(*p.result, *bound), *a);
        }
    return nullptr;
}

// ---- 3. rational functions: partial fractions over ℚ ------------------------------------------------------------

// s with s * r = 1 modulo q, for coprime r and q (the extended Euclidean algorithm).
RationalPolynomial inverse_mod(const RationalPolynomial& r, const RationalPolynomial& q) {
    RationalPolynomial old_r = r % q, cur = q;
    RationalPolynomial old_s = RationalPolynomial::constant(BigRational(1)), s = RationalPolynomial::zero();
    while (!cur.is_zero()) {
        const auto qr = old_r.divmod(cur);
        old_r = cur;
        cur = qr.second;
        RationalPolynomial next = old_s - qr.first * s;
        old_s = s;
        s = next;
    }
    // old_r is the gcd, a nonzero constant since r and q are coprime.
    return old_s.scaled(BigRational(1) / old_r.coefficient(0)) % q;
}

ExprPtr square_root(const BigRational& k) { return algebra::sqrt_expression(k); }

// The integral of c / g^j, for g monic irreducible over ℚ and deg c < deg g.
ExprPtr partial_fraction(const RationalPolynomial& c, const RationalPolynomial& g, unsigned j, const std::string& x) {
    if (c.is_zero()) return nullptr;
    if (g.degree() == 1) {
        ExprPtr lin = algebra::to_expression(g, x);
        const BigRational cc = c.coefficient(0);
        if (j == 1) return b::mul(algebra::to_expression(cc), b::log(b::abs(std::move(lin))));
        // c / (1 - j) * lin^(1 - j), written with the power downstairs: -1 / (2 (x - 1)^2) rather than (x - 1)^(-2)
        const BigRational k = cc / BigRational(1 - static_cast<long long>(j));
        ExprPtr down = j == 2 ? std::move(lin) : b::pow(std::move(lin), b::num(j - 1.0));
        return b::div(algebra::to_expression(k), std::move(down));
    }
    if (g.degree() != 2) throw NoRule("an irreducible factor of degree 3 or more in a denominator is not supported yet");
    if (j > 1) throw NoRule("a repeated irreducible quadratic factor in a denominator is not supported yet");
    // (B x + C) / (x^2 + p x + q) = (B/2) g'/g + (C - B p/2) / ((x + p/2)^2 + k), with k = q - p^2/4.
    const BigRational p = g.coefficient(1), q = g.coefficient(0), B = c.coefficient(1), C = c.coefficient(0);
    ExprPtr out;
    if (B.sign() != 0) out = b::mul(algebra::to_expression(B / BigRational(2)), b::log(b::abs(algebra::to_expression(g, x))));
    const BigRational K = C - B * p / BigRational(2);
    if (K.sign() != 0) {
        const BigRational k = q - p * p / BigRational(4);
        ExprPtr shift = algebra::to_expression(RationalPolynomial({p / BigRational(2), BigRational(1)}), x);
        ExprPtr term;
        if (k.sign() > 0) {   // an arctangent
            ExprPtr s = square_root(k);
            term = b::mul(b::div(algebra::to_expression(K), s->clone()), b::atan(b::div(std::move(shift), s->clone())));
        } else {              // splits over the reals (x^2 - 2): two logarithms
            ExprPtr d = square_root(-k);
            ExprPtr ratio = b::div(b::sub(shift->clone(), d->clone()), b::add(shift->clone(), d->clone()));
            term = b::mul(b::div(algebra::to_expression(K), b::mul(b::num(2), d->clone())), b::log(b::abs(std::move(ratio))));
        }
        out = out ? b::add(std::move(out), std::move(term)) : std::move(term);
    }
    return out;
}

ExprPtr rational(const Expression& f, const std::string& x) {
    algebra::RationalFunction r;
    try {
        r = algebra::to_rational_function(f, x);
    } catch (const std::invalid_argument&) {
        return nullptr;
    }
    const auto qr = r.numerator.divmod(r.denominator);
    ExprPtr out = qr.first.is_zero() ? nullptr : algebra::to_expression(qr.first.antiderivative(), x);
    const RationalPolynomial& rem = qr.second;
    if (rem.is_zero()) return out ? std::move(out) : b::num(0);

    const RationalPolynomial& D = r.denominator;   // monic
    for (const auto& factor : algebra::factor_rational(D).factors) {
        const RationalPolynomial g = factor.first.monic();
        const RationalPolynomial Q = g.pow(factor.second);
        const RationalPolynomial Ni = (rem * inverse_mod(D / Q, Q)) % Q;   // rem/D = sum of Ni/Q (Chinese remainders)
        // Ni = c0 + c1 g + c2 g^2 + ..., so Ni / g^m = c0 / g^m + c1 / g^(m-1) + ...
        RationalPolynomial rest = Ni;
        for (unsigned k = 0; k < factor.second; ++k) {
            const auto step = rest.divmod(g);
            rest = step.first;
            if (ExprPtr term = partial_fraction(step.second, g, factor.second - k, x))
                out = out ? b::add(std::move(out), std::move(term)) : std::move(term);
        }
    }
    return out ? std::move(out) : b::num(0);
}

// ---- 4. substitution: f = g(u) u' --------------------------------------------------------------------------------

void subterms(const Expression& e, const std::string& x, std::vector<const Expression*>& out) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a || !has(e, x)) return;
    out.push_back(&e);
    for (const auto& k : a->args()) subterms(*k, x, out);
}

ExprPtr replace(const Expression& e, const Expression& target, const Expression& with) {
    if (e.equals(target)) return with.clone();
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return e.clone();
    std::vector<ExprPtr> args;
    for (const auto& k : a->args()) args.push_back(replace(*k, target, with));
    return std::make_unique<core::Apply>(a->op(), std::move(args));
}

std::string fresh(const Expression& f) {
    const auto used = core::free_variables(f);
    for (const char* name : {"t", "w", "s", "v", "z", "p", "q"})
        if (!used.count(name)) return name;
    std::string name = "t₁";   // seven letters taken: a subscript prints as t_{1}
    while (used.count(name)) name += "₁";
    return name;
}

ExprPtr substitution(const Expression& f, const std::string& x, int depth) {
    if (depth > 3) return nullptr;
    std::vector<const Expression*> candidates;
    if (auto* a = dynamic_cast<const core::Apply*>(&f))
        for (const auto& k : a->args()) subterms(*k, x, candidates);
    std::stable_sort(candidates.begin(), candidates.end(),
                     [](const Expression* p, const Expression* q) { return core::node_count(*p) > core::node_count(*q); });
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        const Expression& u = *candidates[i];
        bool seen = false;
        for (std::size_t j = 0; j < i && !seen; ++j) seen = candidates[j]->equals(u);
        if (seen) continue;
        ExprPtr du;
        try {
            du = differentiate(u, x);
        } catch (const std::invalid_argument&) {
            continue;
        }
        if (is_literal(*du, 0)) continue;
        Product p;
        try {
            gather(f, core::Rational(1), p);
            gather(*du, core::Rational(-1), p);
        } catch (const std::exception&) {   // a coefficient overflowed
            continue;
        }
        const ExprPtr q = rebuild(p.coefficient, p.factors);
        const std::string t = fresh(f);
        const ExprPtr in_t = replace(*q, u, core::Variable(t));
        if (has(*in_t, x)) continue;
        try {
            Attempt attempt;
            core::StepLog::Group group(steps_log, "Substitute $" + t + " = " + core::step_latex(u) + "$", "",
                                       "then $d" + t + " = " + core::step_latex(*du) + " \\, d" + x +
                                           "$, and the integral becomes $" + tex_integral(*in_t, t) + "$");
            ExprPtr G = integrate(*in_t, t, depth + 1);
            core::Substitution back;
            back.bind(t, u);
            ExprPtr F = back.apply(*G);
            group.result(tex_result(f, x, *F));
            if (steps_log) steps_log->add("Substitute back $" + t + " = " + core::step_latex(u) + "$", tex_tidy(*F));
            attempt.kept = true;
            return F;
        } catch (const NoRule&) {
        }
    }
    return nullptr;
}

// ---- 5. by parts: a polynomial times exp, sin, cos or log of a linear argument -----------------------------------

// Whether p is a polynomial in x, with coefficients that may be other symbols (x - n x^2): differentiating it enough
// times gives 0, and each derivative is built from + - * and whole powers only.
bool polynomial_in(const Expression& p, const std::string& x) {
    std::function<bool(const Expression&)> shape = [&](const Expression& e) {
        if (!has(e, x)) return true;
        if (dynamic_cast<const core::Variable*>(&e)) return true;
        auto* a = dynamic_cast<const core::Apply*>(&e);
        if (!a) return false;
        const std::string& n = a->op().name();
        if (n == "add" || n == "sub" || n == "mul" || n == "neg") return shape(*a->args()[0]) && (a->args().size() < 2 || shape(*a->args()[1]));
        if (n == "div") return shape(*a->args()[0]) && !has(*a->args()[1], x);
        if (n == "pow") {
            core::Rational k;
            return shape(*a->args()[0]) && exact_constant(*a->args()[1], k) && k.is_integer() && k.num() >= 0;
        }
        return false;
    };
    return shape(p);
}

ExprPtr by_parts(const Expression& f, const std::string& x, int depth) {
    if (depth > 6) return nullptr;
    Product p;
    try {
        gather(f, core::Rational(1), p);
    } catch (const std::exception&) {
        return nullptr;
    }
    for (std::size_t i = 0; i < p.factors.size(); ++i) {
        const Expression& t = *p.factors[i].first;
        if (!(p.factors[i].second == core::Rational(1))) continue;
        const bool trig_exp = as(t, "exp") || as(t, "sin") || as(t, "cos");
        // log and the inverse trigonometric functions: their derivatives are algebraic, so they are the u of u dv
        const bool inverse = as(t, "log") || as(t, "asin") || as(t, "acos") || as(t, "atan");
        if (!trig_exp && !inverse) continue;
        if (!linear_slope(*static_cast<const core::Apply&>(t).args()[0], x)) continue;
        auto rest_factors = std::vector<std::pair<ExprPtr, core::Rational>>();
        for (std::size_t j = 0; j < p.factors.size(); ++j)
            if (j != i) rest_factors.emplace_back(p.factors[j].first->clone(), p.factors[j].second);
        const ExprPtr P = rebuild(p.coefficient, rest_factors);
        if (!polynomial_in(*P, x)) continue;   // the other factor must be a polynomial (its coefficients may be symbols)
        if (trig_exp) {   // ∫ P g = P G - ∫ P' G
            ExprPtr G = table(t, x);
            ExprPtr dP = differentiate(*P, x);
            core::StepLog::Group group(steps_log, "Integrate by parts", "",
                                       "with $u = " + core::step_latex(*P) + "$ and $dv = " + core::step_latex(t) + " \\, d" + x +
                                           "$: $\\int u \\, dv = uv - \\int v \\, du$");
            ExprPtr rest = is_literal(*dP, 0) ? b::num(0) : integrate(*core::simplify(*b::mul(std::move(dP), G->clone())), x, depth + 1);
            ExprPtr F = b::sub(b::mul(P->clone(), std::move(G)), std::move(rest));
            group.result(tex_result(f, x, *F));
            return F;
        }
        // ∫ P t = Q t - ∫ Q t', with Q = ∫ P and t a log or an inverse trigonometric function
        core::StepLog::Group group(steps_log, "Integrate by parts", "",
                                   "with $u = " + core::step_latex(t) + "$ and $dv = " + core::step_latex(*P) + " \\, d" + x +
                                       "$: $\\int u \\, dv = uv - \\int v \\, du$");
        ExprPtr Q = integrate(*P, x, depth + 1);
        ExprPtr rest = integrate(*core::simplify(*b::mul(Q->clone(), differentiate(t, x))), x, depth + 1);
        ExprPtr F = b::sub(b::mul(std::move(Q), t.clone()), std::move(rest));
        group.result(tex_result(f, x, *F));
        return F;
    }
    return nullptr;
}

// sin(u)^2, cos(u)^2 and tan(u)^2 rewritten with an identity into something the table has; nullptr for anything else.
ExprPtr power_reduced(const Expression& f, const std::string& x) {
    const auto* p = as(f, "pow");
    if (!p || !is_literal(*p->args()[1], 2)) return nullptr;
    const auto* t = dynamic_cast<const core::Apply*>(p->args()[0].get());
    if (!t || t->args().size() != 1 || !linear_slope(*t->args()[0], x)) return nullptr;
    const std::string& n = t->op().name();
    const Expression& u = *t->args()[0];
    if (n == "tan") return b::sub(b::div(b::num(1), b::pow(b::cos(u.clone()), b::num(2))), b::num(1));
    if (n != "sin" && n != "cos") return nullptr;
    ExprPtr half = b::div(b::num(1), b::num(2)), wave = b::div(b::cos(core::simplify(*b::mul(b::num(2), u.clone()))), b::num(2));
    return n == "sin" ? b::sub(std::move(half), std::move(wave)) : b::add(std::move(half), std::move(wave));
}

// ---- the driver ------------------------------------------------------------------------------------------------------

ExprPtr integrate(const Expression& f_in, const std::string& x, int depth) {
    if (depth > 12) throw NoRule("the integral of " + core::pretty(f_in) + " went too deep");
    const ExprPtr fp = core::simplify(f_in);
    const Expression& f = *fp;
    if (!has(f, x)) {
        ExprPtr F = b::mul(f.clone(), b::var(x));
        if (steps_log) steps_log->add("Integrate a constant", tex_result(f, x, *F));
        return F;
    }

    // 1. linearity: a sum term by term (one step for the whole sum, not one per +)
    if (as(f, "add") || as(f, "sub")) {
        const auto* a = static_cast<const core::Apply*>(&f);
        const bool outer = !in_sum;
        std::unique_ptr<core::StepLog::Group> group;
        if (outer) group = std::make_unique<core::StepLog::Group>(steps_log, "Integrate term by term", "", "the integral of a sum is the sum of the integrals");
        in_sum = true;
        struct Reset {
            bool outer;
            ~Reset() {
                if (outer) in_sum = false;
            }
        } reset{outer};
        ExprPtr l = integrate(*a->args()[0], x, depth), r = integrate(*a->args()[1], x, depth);
        ExprPtr F = as(f, "add") ? b::add(std::move(l), std::move(r)) : b::sub(std::move(l), std::move(r));
        if (group) group->result(tex_result(f, x, *F));
        return F;
    }
    const bool term = in_sum;   // terms of the sum don't make their own sums term by term (a product inside may)
    in_sum = false;
    struct Restore {
        bool value;
        ~Restore() { in_sum = value; }
    } restore{term};
    if (const auto* a = as(f, "neg")) {
        core::StepLog::Group group(steps_log, "Take the sign out");
        ExprPtr F = b::neg(integrate(*a->args()[0], x, depth));
        group.result(tex_result(f, x, *F));
        return F;
    }
    if (as(f, "mul") || as(f, "div")) {
        Product p;
        bool gathered = true;
        try {
            gather(f, core::Rational(1), p);
        } catch (const std::exception&) {
            gathered = false;
        }
        if (gathered) {
            // cos(x) / cos(x), x (1/x): integrate what is left once the factors have cancelled
            if (const ExprPtr left = rebuild(p.coefficient, p.factors); core::node_count(*left) < core::node_count(f))
                return integrate(*left, x, depth);
            std::vector<std::pair<ExprPtr, core::Rational>> constant, varying;
            for (auto& factor : p.factors) (has(*factor.first, x) ? varying : constant).push_back(std::move(factor));
            if (!(p.coefficient == core::Rational(1)) || !constant.empty()) {
                ExprPtr c = rebuild(p.coefficient, constant);
                const ExprPtr rest = rebuild(core::Rational(1), varying);
                core::StepLog::Group group(steps_log, "Take the constant out", "",
                                           "$\\int c f = c \\int f$, with $c = " + core::step_latex(*c) + "$");
                ExprPtr F = b::mul(std::move(c), integrate(*rest, x, depth));
                group.result(tex_result(f, x, *F));
                return F;
            }
        }
    }
    // 2-5
    if (ExprPtr r = table(f, x)) {
        if (steps_log) steps_log->add("Use a standard integral", tex_result(f, x, *r));
        return r;
    }
    if (const ExprPtr g = power_reduced(f, x)) {
        core::StepLog::Group group(steps_log, "Rewrite with an identity", "",
                                   "$" + core::step_latex(f) + " = " + core::step_latex(*g) + "$");
        ExprPtr F = integrate(*g, x, depth + 1);
        group.result(tex_result(f, x, *F));
        return F;
    }
    std::string unsupported;   // partial fractions may not handle a factor, while substitution still can
    try {
        if (ExprPtr r = rational(f, x)) {
            if (steps_log)
                steps_log->add("Use partial fractions", tex_result(f, x, *r),
                               "divide out the polynomial part, split the rest over the factors of the denominator, "
                               "and integrate each fraction");
            return r;
        }
    } catch (const NoRule& e) {
        unsupported = e.what();
    }
    if (ExprPtr r = substitution(f, x, depth)) return r;
    if (ExprPtr r = by_parts(f, x, depth)) return r;
    if (!unsupported.empty()) throw NoRule(unsupported);
    throw NoRule("no rule for the integral of " + core::pretty(f) + " with respect to " + x);
}

} // namespace

core::ExprPtr antiderivative(const core::Expression& f, const std::string& var, core::StepLog* steps) {
    // The log is in effect for this call only (antiderivative can be called again from inside, e.g. by a solver).
    struct Scope {
        core::StepLog* saved_log;
        bool saved_sum;
        ~Scope() {
            steps_log = saved_log;
            in_sum = saved_sum;
        }
    } scope{steps_log, in_sum};
    steps_log = steps;
    in_sum = false;
    // The shorter of the simplified form and the one with like terms gathered (2 * (1/2 * sin(x^2)) is sin(x^2)).
    const ExprPtr F = integrate(f, var, 0);
    ExprPtr plain = core::simplify(*F);
    ExprPtr gathered = core::combine_like_terms(*F);
    ExprPtr best = core::node_count(*gathered) < core::node_count(*plain) ? std::move(gathered) : std::move(plain);
    if (steps) steps->add("Simplify", tex_integral(f, var) + " = " + core::step_latex(*best) + " + C",
                          "and add the constant of integration");
    return best;
}

} // namespace calculus
} // namespace cppmath
