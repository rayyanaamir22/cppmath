#include "cppmath/calculus/limit.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Rational.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/ValueInterpretation.hpp"
#include "cppmath/core/Variable.hpp"
#include "cppmath/utils/format.hpp"
#include <algorithm>
#include <optional>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <vector>

namespace cppmath {
namespace calculus {

namespace b = core::build;
using core::ExprPtr;

namespace {
constexpr double inf = std::numeric_limits<double>::infinity();

// f at var = x. The real interpretation has no comparisons, so a piecewise function (if(x > 0, ...)) is evaluated
// through the general value interpretation instead.
double value_at(const core::Expression& f, const std::string& var, double x) {
    core::Environment<double> env;
    env.bind(var, x);
    try {
        return core::evaluate_real(f, env);
    } catch (const std::out_of_range&) {   // an operator the real interpretation doesn't define
        core::Environment<core::Value> values;
        values.bind(var, core::Value::real(x));
        return core::evaluate_value(f, values).as_real();
    }
}

// ---- numerically ------------------------------------------------------------------------------------------------

struct Estimate {
    double value = NAN;   // the limit, or ±inf when the values grow without bound
    double error = inf;   // an estimate of |value − limit| (0 for a detected divergence)
};

// The limit of f(x(h)) as h → 0⁺, where x(h) = a + s·h·scale for a finite a, and s/h at infinity.
//
// Richardson extrapolation: with h_k = h₀/2ᵏ, a function analytic in h has f_k = L + c₁h_k + c₂h_k² + ..., and the
// Neville table T[i][j] = T[i][j−1] + (T[i][j−1] − T[i−1][j−1]) / (2ʲ − 1) removes one power of h per column. The
// entry with the smallest difference from its neighbours is the estimate. The step stops at about 10⁻⁷, before
// cancellation in 0/0 forms (1 − cos h, for instance) swamps the values; the noisy late entries then disagree with
// their neighbours and are not chosen.
Estimate estimate(const core::Expression& f, const std::string& var, double a, int s) {
    const bool at_infinity = std::isinf(a);
    const double scale = at_infinity ? 1 : std::max(1.0, std::abs(a));
    auto x_of = [&](double h) { return at_infinity ? s / h : a + s * h * scale; };
    auto sample = [&](double h) {
        try {
            return value_at(f, var, x_of(h));
        } catch (const std::exception&) {
            return static_cast<double>(NAN);
        }
    };

    // Divergence first: much closer in, are the values huge, of one sign, and growing?
    {
        std::vector<double> tail;
        for (double h = 1e-4; h >= 1e-12; h /= 10) tail.push_back(sample(h));
        bool grows = true;
        for (std::size_t i = 0; i < tail.size(); ++i) {
            if (std::isnan(tail[i]) || (i > 0 && (std::signbit(tail[i]) != std::signbit(tail[0]) ||
                                                   std::abs(tail[i]) < std::abs(tail[i - 1]))))
                grows = false;
        }
        if (grows && (std::isinf(tail.back()) || std::abs(tail.back()) > 1e6 * std::max(1.0, std::abs(tail.front()))))
            return {std::signbit(tail.back()) ? -inf : inf, 0};
    }

    constexpr int K = 20, max_columns = 8;
    std::vector<std::vector<double>> t(K);
    Estimate best;
    double h = 0.1;
    for (int i = 0; i < K; ++i, h /= 2) {
        t[i].push_back(sample(h));
        for (int j = 1; j <= std::min(i, max_columns); ++j)
            t[i].push_back(t[i][j - 1] + (t[i][j - 1] - t[i - 1][j - 1]) / (std::ldexp(1.0, j) - 1));
        // Each entry is judged against the previous estimate of the same order (the entry above it), or for a new
        // diagonal entry, against the lower-order estimate beside it.
        for (int j = 1; j < static_cast<int>(t[i].size()); ++j) {
            const double candidate = t[i][j];
            const double err = j < static_cast<int>(t[i - 1].size()) ? std::abs(candidate - t[i - 1][j])
                                                                      : std::abs(candidate - t[i][j - 1]);
            if (std::isfinite(candidate) && err < best.error) best = {candidate, err};
        }
    }
    return best;
}

bool confident(const Estimate& e) {
    return std::isinf(e.value) || (std::isfinite(e.value) && e.error <= 1e-7 * std::max(1.0, std::abs(e.value)));
}

// ---- symbolically: the limit laws over the extended reals ----------------------------------------------------------

enum class Kind { Finite, PosInf, NegInf, Unknown };

struct Lim {
    Kind kind = Kind::Unknown;
    ExprPtr expr;      // Finite: the exact limit
    double value = 0;  // Finite: its value
};

Lim unknown() { return {}; }
Lim infinite(int sign) { return {sign > 0 ? Kind::PosInf : Kind::NegInf, nullptr, sign > 0 ? inf : -inf}; }

bool is_inf(const Lim& l) { return l.kind == Kind::PosInf || l.kind == Kind::NegInf; }
int inf_sign(const Lim& l) { return l.kind == Kind::PosInf ? 1 : -1; }

const core::Apply* as_op(const core::Expression& e, const char* name) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    return a && a->op().name() == name ? a : nullptr;
}

bool literal(const core::Expression& e, double& v) {
    if (auto* c = dynamic_cast<const core::Constant*>(&e)) return v = c->value(), true;
    if (auto* n = as_op(e, "neg"))
        if (auto* c = dynamic_cast<const core::Constant*>(n->args()[0].get())) return v = -c->value(), true;
    return false;
}

// Whether e applies `name` anywhere.
bool uses(const core::Expression& e, const char* name) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return false;
    if (a->op().name() == name) return true;
    for (const auto& k : a->args())
        if (uses(*k, name)) return true;
    return false;
}

// 1/e, written without a new layer where possible: 1/(1/y) = y, 1/(a/b) = b/a, 1/exp(u) = exp(−u), 1/b^c = b^(−c).
// The rewrites of indeterminate forms build reciprocals, and L'Hôpital's rule does far better on these forms.
ExprPtr reciprocal(const core::Expression& e) {
    if (auto* d = as_op(e, "div")) {
        double one;
        if (literal(*d->args()[0], one) && one == 1) return d->args()[1]->clone();
        return b::div(d->args()[1]->clone(), d->args()[0]->clone());
    }
    if (auto* x = as_op(e, "exp")) return core::simplify(*b::exp(b::neg(x->args()[0]->clone())));
    if (auto* p = as_op(e, "pow")) return core::simplify(*b::pow(p->args()[0]->clone(), b::neg(p->args()[1]->clone())));
    if (auto* n = as_op(e, "neg")) return b::neg(reciprocal(*n->args()[0]));
    return b::div(b::num(1), e.clone());
}

// num / den with common factors cancelled. Both sides are flattened into a constant times a product of bases raised
// to numeric powers (x / x^3 is x^(−2)); equal bases are merged and the quotient rebuilt. L'Hôpital's rule needs this:
// after differentiating, (−1/x²)/(1 + 1/x) over −1/x² is still 0/0 until the 1/x² factors cancel.
ExprPtr cancel(const core::Expression& num, const core::Expression& den) {
    struct Factor {
        ExprPtr base;
        double power;
    };
    std::vector<Factor> factors;
    double constant = 1;
    std::function<void(const core::Expression&, double)> flatten = [&](const core::Expression& e, double power) {
        double v;
        if (literal(e, v) && v != 0) {
            constant *= std::pow(v, power);
            return;
        }
        if (auto* n = as_op(e, "neg")) {
            constant = -constant;
            return flatten(*n->args()[0], power);
        }
        if (auto* m = as_op(e, "mul")) {
            flatten(*m->args()[0], power);
            return flatten(*m->args()[1], power);
        }
        if (auto* d = as_op(e, "div")) {
            flatten(*d->args()[0], power);
            return flatten(*d->args()[1], -power);
        }
        if (auto* p = as_op(e, "pow"))
            if (literal(*p->args()[1], v)) return flatten(*p->args()[0], power * v);
        for (auto& f : factors)
            if (f.base->equals(e)) {
                f.power += power;
                return;
            }
        factors.push_back({e.clone(), power});
    };
    flatten(num, 1);
    flatten(den, -1);
    ExprPtr top, bottom;
    auto times = [](ExprPtr acc, ExprPtr f) { return acc ? b::mul(std::move(acc), std::move(f)) : std::move(f); };
    for (auto& f : factors) {
        if (f.power == 0) continue;
        const double p = std::abs(f.power);
        ExprPtr term = p == 1 ? std::move(f.base) : b::pow(std::move(f.base), b::num(p));
        if (f.power > 0) top = times(std::move(top), std::move(term));
        else bottom = times(std::move(bottom), std::move(term));
    }
    // The constant as an exact fraction where it is one (6/4 is 3/2, not 1.5).
    ExprPtr c = b::num(std::abs(constant));
    try {
        const core::Rational q = core::Rational::from_decimal(std::abs(constant));
        if (q.den() != 1 && q.den() < 1000000 && std::abs(q.to_double() - std::abs(constant)) <= 1e-15 * std::abs(constant))
            c = b::div(b::num(static_cast<double>(q.num())), b::num(static_cast<double>(q.den())));
    } catch (const std::exception&) {
    }
    top = top ? (std::abs(constant) == 1 ? std::move(top) : b::mul(std::move(c), std::move(top))) : std::move(c);
    if (constant < 0) top = b::neg(std::move(top));
    return core::simplify(*(bottom ? b::div(std::move(top), std::move(bottom)) : std::move(top)));
}

// Whether e is bounded whatever its argument: sin, cos and atan of anything, and their negations and multiples.
bool bounded(const core::Expression& e) {
    double v;
    if (literal(e, v)) return true;
    if (as_op(e, "sin") || as_op(e, "cos") || as_op(e, "atan")) return true;
    if (auto* n = as_op(e, "neg")) return bounded(*n->args()[0]);
    if (auto* m = as_op(e, "mul")) return bounded(*m->args()[0]) && bounded(*m->args()[1]);
    return false;
}

class Limiter {
public:
    Limiter(const std::string& var, const core::Expression& point, double a, int side)
        : var_(var), point_(point), a_(a), side_(side) {}

    int lhopital = 0;                   // how many times L'Hôpital's rule was applied
    core::StepLog* log = nullptr;       // where the rewrites and L'Hôpital steps go, if anywhere
    std::string where;                  // the limit's subscript in LaTeX, e.g. "x \\to 0^{+}"
    std::string standard;               // the LaTeX of the last standard-limit step, "\lim ... = e^{a}" (empty if none)

    // "\lim_{x \to 0} e", for a step.
    std::string lim(const core::Expression& e) const { return "\\lim_{" + where + "} " + core::step_latex(e); }

    Lim of(const core::Expression& e) {
        if (++depth_ > 60) return unknown();   // a rewrite that keeps returning to itself
        Lim r = compute(e);
        --depth_;
        return r;
    }

private:
    // A finite limit from an exact expression, if it evaluates to a finite number.
    Lim finite(ExprPtr e) const {
        // simplify's form, or with like terms gathered, whichever is shorter (pi / 2 rather than 1 / 2 * pi, but
        // 2 * x rather than x + x).
        ExprPtr tidy = core::simplify(*e);
        try {
            ExprPtr gathered = core::combine_like_terms(*tidy);
            if (gathered->toString().size() < tidy->toString().size()) tidy = std::move(gathered);
        } catch (const std::exception&) {
        }
        double v;
        try {
            v = core::evaluate_real(*tidy);
        } catch (const std::exception&) {
            return unknown();
        }
        if (!std::isfinite(v)) return unknown();
        return {Kind::Finite, std::move(tidy), v};
    }

    static bool zero(const Lim& l) { return l.kind == Kind::Finite && std::abs(l.value) <= 1e-12; }
    static int sign(double v) { return v > 0 ? 1 : v < 0 ? -1 : 0; }

    // The sign of e just beside the point, on the side of approach (or far out, at ±∞); 0 if it isn't one sign there.
    int sign_near(const core::Expression& e) const {
        const double scale = std::max(1.0, std::abs(a_));
        int s = 0;
        for (double h : {1e-5, 1e-7, 1e-9}) {
            double v;
            try {
                v = value_at(e, var_, std::isinf(a_) ? (a_ > 0 ? 1 : -1) / h : a_ + side_ * h * scale);
            } catch (const std::exception&) {
                return 0;
            }
            const int here = sign(v);
            if (here == 0 || (s != 0 && here != s)) return 0;
            s = here;
        }
        return s;
    }

    Lim lhopital_rule(const core::Expression& num, const core::Expression& den, const char* form) {
        if (laws_only_) return unknown();
        if (++lhopital > 12) return unknown();
        ExprPtr dn = core::combine_like_terms(*differentiate(num, var_));
        ExprPtr dd = core::combine_like_terms(*differentiate(den, var_));
        const ExprPtr next = cancel(*dn, *dd);
        if (log)
            log->add("Apply L'Hôpital's rule", lim(*next),
                     std::string("the limit has the form $") + form + "$, so differentiate the numerator and the denominator");
        return of(*next);
    }

    // ∞ − ∞: a − c = (1/c − 1/a) / (1/(a·c)), a 0/0 form.
    Lim difference_of_infinities(const core::Expression& a, const core::Expression& c) {
        ExprPtr numerator = b::sub(reciprocal(c), reciprocal(a));
        ExprPtr denominator = b::mul(reciprocal(a), reciprocal(c));
        const ExprPtr next = cancel(*core::simplify(*numerator), *core::simplify(*denominator));
        if (log) log->add("Rewrite as one fraction", lim(*next), "the limit has the form $\\infty - \\infty$");
        return of(*next);
    }

    Lim sum(const core::Expression& a, const core::Expression& c, int sign_c) {   // a + sign_c · c
        Lim A = of(a), C = of(c);
        if (A.kind == Kind::Unknown || C.kind == Kind::Unknown) return unknown();
        if (A.kind == Kind::Finite && C.kind == Kind::Finite)
            return finite(sign_c > 0 ? b::add(std::move(A.expr), std::move(C.expr)) : b::sub(std::move(A.expr), std::move(C.expr)));
        const int sa = is_inf(A) ? inf_sign(A) : 0, sc = is_inf(C) ? sign_c * inf_sign(C) : 0;
        if (sa && sc && sa != sc) {   // ∞ − ∞: a + sign_c·c = a − d with d = −sign_c·c, both tending to ∞ alike
            ExprPtr d = sign_c > 0 ? b::neg(c.clone()) : c.clone();
            // a − d = a (1 − d/a): if d/a tends to r ≠ 1 the difference is infinite, with the sign of a(1 − r). Only
            // when r = 1 (the terms grow alike) is the finer rewrite to a 0/0 form needed.
            const int saved = lhopital;
            const std::optional<core::StepLog::Checkpoint> mark = log ? std::optional<core::StepLog::Checkpoint>(log->checkpoint()) : std::nullopt;
            Lim r;
            {
                core::StepLog::Group group(log, "Compare the growth of the terms", lim(*b::div(d->clone(), a.clone())),
                                           "the limit has the form $\\infty - \\infty$; the ratio of the terms decides which one wins");
                r = of(*b::div(d->clone(), a.clone()));
            }
            if (r.kind == Kind::Finite && std::abs(r.value - 1) > 1e-12) return infinite(sa * (r.value < 1 ? 1 : -1));
            if (is_inf(r)) return infinite(inf_sign(r) > 0 ? -sa : sa);   // d dominates: d/a → +∞ since both share a sign
            lhopital = saved;
            if (log) log->rollback(*mark);   // the terms grow alike: that comparison settles nothing
            return difference_of_infinities(a, *d);
        }
        return infinite(sa ? sa : sc);
    }

    // 0 · ∞ for u → 0, v → ±∞, as a quotient L'Hôpital's rule can take: v / (1/u) (∞/∞), or u / (1/v) (0/0). Which
    // works depends on what differentiates well: a log or inverse trig factor belongs upstairs (its derivative is
    // algebraic), an exponential downstairs. The other order is tried if the first fails.
    Lim zero_times_infinity(const core::Expression& u, const core::Expression& v) {
        const bool zero_on_top = !uses(u, "exp") && (uses(u, "log") || uses(u, "atan") || uses(u, "asin"));
        // Built as a plain quotient: cancelling here would turn it straight back into the product.
        auto attempt = [&](bool top) {
            const ExprPtr q = top ? b::div(u.clone(), reciprocal(v)) : b::div(v.clone(), reciprocal(u));
            if (log) log->add("Rewrite the product as a quotient", lim(*q), "the limit has the form $0 \\cdot \\infty$");
            return of(*q);
        };
        const int saved = lhopital;
        const std::optional<core::StepLog::Checkpoint> mark = log ? std::optional<core::StepLog::Checkpoint>(log->checkpoint()) : std::nullopt;
        Lim r = attempt(zero_on_top);
        if (r.kind == Kind::Unknown) {
            lhopital = saved;
            if (log) log->rollback(*mark);   // the first quotient led nowhere: its steps go
            r = attempt(!zero_on_top);
        }
        return r;
    }

    Lim product(const core::Expression& u, const core::Expression& v) {
        Lim U = of(u), V = of(v);
        // The squeeze theorem: a factor tending to 0 times a bounded one (sin, cos, atan of anything) tends to 0.
        if ((zero(U) && bounded(v)) || (zero(V) && bounded(u))) return finite(b::num(0));
        if (U.kind == Kind::Unknown || V.kind == Kind::Unknown) return unknown();
        if (U.kind == Kind::Finite && V.kind == Kind::Finite) return finite(b::mul(std::move(U.expr), std::move(V.expr)));
        if (zero(U) && is_inf(V)) return zero_times_infinity(u, v);
        if (zero(V) && is_inf(U)) return zero_times_infinity(v, u);
        const int su = is_inf(U) ? inf_sign(U) : sign(U.value), sv = is_inf(V) ? inf_sign(V) : sign(V.value);
        return infinite(su * sv);
    }

    Lim quotient(const core::Expression& u, const core::Expression& v) {
        Lim U = of(u), V = of(v);
        if (U.kind == Kind::Unknown || V.kind == Kind::Unknown) return unknown();
        if ((zero(U) && zero(V)) || (is_inf(U) && is_inf(V))) return lhopital_rule(u, v, zero(U) ? "\\frac{0}{0}" : "\\frac{\\infty}{\\infty}");
        if (U.kind == Kind::Finite && V.kind == Kind::Finite && !zero(V))
            return finite(b::div(std::move(U.expr), std::move(V.expr)));
        if (U.kind == Kind::Finite && is_inf(V)) return finite(b::num(0));
        // c/0 or ∞/0 or ∞/c: infinite, with the sign of the numerator times that of the denominator near the point.
        const int su = is_inf(U) ? inf_sign(U) : sign(U.value);
        const int sv = zero(V) ? sign_near(v) : (is_inf(V) ? inf_sign(V) : sign(V.value));
        if (su == 0 || sv == 0) return unknown();
        return infinite(su * sv);
    }

    // The limit of e by the limit laws alone: no L'Hôpital's rule, and no steps recorded. Unknown if they don't settle it.
    Lim by_laws(const core::Expression& e) {
        const bool saved_mode = laws_only_;
        const int saved_depth = depth_;
        core::StepLog* const saved_log = log;
        laws_only_ = true;
        log = nullptr;
        Lim r;
        try {
            r = of(e);
        } catch (const std::exception&) {   // no rule for some part of e: the generic route decides
        }
        laws_only_ = saved_mode;
        depth_ = saved_depth;
        log = saved_log;
        return r;
    }

    // 1^∞ by the standard limit (1 + a/t)^t → e^a: for u → 1 and v → ±∞, u^v = ((1 + w)^(1/w))^(w·v) with w = u − 1 → 0,
    // so u^v → e^L where L = lim (u − 1)·v. Used only when the limit laws give a finite L once common factors cancel
    // ((2/x)·3x = 6); otherwise unknown, and the caller goes through the exponential.
    Lim standard_limit(const core::Expression& u, const core::Expression& v) {
        ExprPtr exponent;
        try {
            const ExprPtr w = core::combine_like_terms(*b::sub(u.clone(), b::num(1)));
            exponent = cancel(*b::mul(w->clone(), v.clone()), *b::num(1));
        } catch (const std::exception&) {
            return unknown();
        }
        const Lim L = by_laws(*exponent);
        if (L.kind != Kind::Finite) return unknown();
        Lim r = finite(b::exp(L.expr->clone()));
        if (r.kind == Kind::Finite && log) {
            standard = lim(*b::pow(u.clone(), v.clone())) + " = " + core::step_latex(*r.expr);
            log->add("Use the standard limit $(1 + \\frac{a}{u})^{u} \\to e^{a}$", standard,
                     "the limit has the form $1^{\\infty}$, and the base minus $1$, times the exponent, tends to $a = " +
                         core::step_latex(*L.expr) + "$");
        }
        return r;
    }

    Lim power(const core::Expression& u, const core::Expression& v) {
        if (!core::contains_variable(v, var_)) {
            double p;
            try {
                p = core::evaluate_real(v);
            } catch (const std::exception&) {
                return unknown();
            }
            Lim U = of(u);
            switch (U.kind) {
                case Kind::Unknown: return unknown();
                case Kind::Finite:
                    if (zero(U) && p < 0) return of(*b::div(b::num(1), b::pow(u.clone(), b::num(-p))));   // 1 / u^|p|
                    return finite(b::pow(std::move(U.expr), v.clone()));
                case Kind::PosInf: return p > 0 ? infinite(1) : p < 0 ? finite(b::num(0)) : finite(b::num(1));
                case Kind::NegInf:
                    if (p != std::floor(p)) return unknown();
                    if (p == 0) return finite(b::num(1));
                    if (p < 0) return finite(b::num(0));
                    return infinite(std::fmod(p, 2) == 0 ? 1 : -1);
            }
        }
        Lim U = of(u);
        if (U.kind == Kind::Finite && U.value > 0) {
            Lim V = of(v);
            if (V.kind == Kind::Finite) return finite(b::pow(std::move(U.expr), std::move(V.expr)));
            if (is_inf(V) && std::abs(U.value - 1) > 1e-12)   // c^±∞ for c ≠ 1
                return (U.value > 1) == (inf_sign(V) > 0) ? infinite(1) : finite(b::num(0));
            if (is_inf(V)) {   // 1^∞
                Lim r = standard_limit(u, v);
                if (r.kind != Kind::Unknown) return r;
            }
        }
        // The rest of 1^∞, 0⁰, ∞⁰, and anything else: u^v = exp(v · log u), for u > 0 near the point.
        const ExprPtr rewritten = b::exp(b::mul(v.clone(), b::log(u.clone())));
        if (log) log->add("Rewrite as an exponential", lim(*rewritten), "$u^{v} = e^{v \\ln u}$, and the exponent's limit decides");
        return of(*rewritten);
    }

    // f(u) for a one-argument function: continuous functions pass the limit through; the rest by cases.
    Lim function(const core::Apply& node) {
        const std::string& name = node.op().name();
        const core::Expression& u = *node.args()[0];
        Lim U = of(u);
        if (U.kind == Kind::Unknown) return unknown();
        auto apply = [&](ExprPtr arg) {
            std::vector<ExprPtr> args;
            args.push_back(std::move(arg));
            return finite(std::make_unique<core::Apply>(node.op(), std::move(args)));
        };
        if (U.kind == Kind::Finite) {
            if (name == "log") {
                if (zero(U)) return infinite(-1);   // log(0⁺) = −∞
                if (U.value < 0) return unknown();
            }
            if (name == "sqrt" && U.value < -1e-12) return unknown();
            if ((name == "asin" || name == "acos") && std::abs(U.value) > 1 + 1e-12) return unknown();
            if (name == "tan" && std::abs(std::cos(U.value)) < 1e-12)   // a pole: as sin / cos, for the side's sign
                return quotient(*b::sin(u.clone()), *b::cos(u.clone()));
            return apply(std::move(U.expr));
        }
        const int s = inf_sign(U);
        if (name == "exp") return s > 0 ? infinite(1) : finite(b::num(0));
        if (name == "log" || name == "sqrt") return s > 0 ? infinite(1) : unknown();
        if (name == "atan") return finite(s > 0 ? b::div(b::pi(), b::num(2)) : b::neg(b::div(b::pi(), b::num(2))));
        if (name == "sinh") return infinite(s);
        if (name == "cosh" || name == "abs") return infinite(1);
        return unknown();   // sin, cos, tan oscillate; asin, acos are undefined
    }

    Lim compute(const core::Expression& e) {
        if (!core::contains_variable(e, var_)) return finite(e.clone());
        if (dynamic_cast<const core::Variable*>(&e)) return std::isinf(a_) ? infinite(a_ > 0 ? 1 : -1) : finite(point_.clone());
        auto* a = dynamic_cast<const core::Apply*>(&e);
        if (!a) return unknown();   // a binder over var: not handled symbolically
        const std::string& n = a->op().name();
        const auto& k = a->args();
        if (n == "add") return sum(*k[0], *k[1], 1);
        if (n == "sub") return sum(*k[0], *k[1], -1);
        if (n == "neg") {
            Lim l = of(*k[0]);
            if (l.kind == Kind::Finite) return finite(b::neg(std::move(l.expr)));
            return is_inf(l) ? infinite(-inf_sign(l)) : unknown();
        }
        if (n == "mul") return product(*k[0], *k[1]);
        if (n == "div") return quotient(*k[0], *k[1]);
        if (n == "pow") return power(*k[0], *k[1]);
        for (const char* f : {"exp", "log", "sqrt", "sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh", "abs"})
            if (n == f) return function(*a);
        return unknown();   // if, factorial, ...: continuity isn't known
    }

    const std::string& var_;
    const core::Expression& point_;
    double a_;
    int side_;
    int depth_ = 0;
    bool laws_only_ = false;   // whether L'Hôpital's rule is off (see by_laws)
};

// ---- one side, then both --------------------------------------------------------------------------------------

struct Sided {
    ExprPtr value;
    double numeric = NAN;
    bool exact = false;
    std::string method;
};

ExprPtr infinity_expr(double v) { return v > 0 ? b::infinity() : b::neg(b::infinity()); }

std::string describe(double v) { return std::isinf(v) ? (v > 0 ? "inf" : "-inf") : utils::format_number(v); }

// One side of the limit of g at a (finite, or ±∞ with s its sign). `alternative`, if given, is the same limit
// rewritten at 0⁺ (x → 1/x for ±∞), tried symbolically when g itself gives nothing.
// The subscript of a limit in LaTeX: x \to 0, x \to 0^{+}, x \to \infty.
std::string subscript(const std::string& var, const core::Expression& point, double a, int s, bool one_sided) {
    if (std::isinf(a)) return var + " \\to " + (a > 0 ? "\\infty" : "-\\infty");
    std::string p = core::step_latex(point);
    // 0^{+}, but \left(\frac{\pi}{2}\right)^{-}: a compound point needs brackets under the side's sign
    const bool simple = p.find_first_of(" \\{") == std::string::npos;
    if (one_sided) p = (simple ? p : "\\left(" + p + "\\right)") + "^{" + (s > 0 ? "+" : "-") + "}";
    return var + " \\to " + p;
}

Sided one_side(const core::Expression& g, const std::string& var, const core::Expression& point, double a, int s,
               const core::Expression* alternative = nullptr, core::StepLog* log = nullptr, bool one_sided = true) {
    Limiter limiter(var, point, a, s);
    limiter.log = log;
    limiter.where = subscript(var, point, a, s, one_sided);
    const std::optional<core::StepLog::Checkpoint> start = log ? std::optional<core::StepLog::Checkpoint>(log->checkpoint()) : std::nullopt;
    Lim symbolic = limiter.of(g);
    if (symbolic.kind == Kind::Unknown && alternative) {
        if (log) {
            log->rollback(*start);
            log->add("Substitute $" + var + " = \\frac{1}{" + var + "}$", "", "a limit at infinity becomes a limit at $0$ from the right");
        }
        const ExprPtr origin = b::num(0);   // must outlive the Limiter, which keeps a reference to its point
        Limiter again(var, *origin, 0, 1);
        again.log = log;
        again.where = var + " \\to 0^{+}";
        symbolic = again.of(*alternative);
        limiter.lhopital = again.lhopital;
    }
    const Estimate numeric = estimate(g, var, a, s);
    const bool sure = confident(numeric);
    const std::string how = limiter.lhopital ? "L'Hôpital's rule (" + std::to_string(limiter.lhopital) +
                                                   (limiter.lhopital == 1 ? " time)" : " times)")
                                             : "limit laws";
    // The last step: the value, by direct substitution when nothing else was needed.
    const std::string lim_g = "\\lim_{" + limiter.where + "} " + core::step_latex(g);
    auto conclude = [&](const core::Expression& value) {
        if (!log) return;
        const std::string result = lim_g + " = " + core::step_latex(value);
        if (result == limiter.standard) return;   // the standard-limit step already says so
        const bool direct = log->checkpoint().size == start->size && limiter.lhopital == 0;
        log->add(direct ? "Substitute" : "Evaluate", result,
                 direct ? "the limit laws: the function is continuous there, or its parts' limits combine" : "");
    };
    if (symbolic.kind == Kind::Finite) {
        const bool agrees = !sure || (std::isfinite(numeric.value) &&
                                      std::abs(numeric.value - symbolic.value) <= 1e-6 * std::max(1.0, std::abs(symbolic.value)));
        if (agrees) {
            conclude(*symbolic.expr);
            return {std::move(symbolic.expr), symbolic.value, true, how};
        }
    } else if (is_inf(symbolic)) {
        const double v = inf_sign(symbolic) > 0 ? inf : -inf;
        if (!sure || numeric.value == v) {
            conclude(*infinity_expr(v));
            return {infinity_expr(v), v, true, how};
        }
    }
    // The symbolic route failed, or disagreed with a reliable estimate: the estimate is the answer.
    if (log) log->rollback(*start);
    if (!sure) throw std::domain_error("limit: no limit found (the values don't settle as the variable approaches the point)");
    if (std::isinf(numeric.value)) {
        if (log) log->add("Estimate numerically", lim_g + " = " + core::step_latex(*infinity_expr(numeric.value)), "the values grow without bound");
        return {infinity_expr(numeric.value), numeric.value, true, "numerical (the values grow without bound)"};
    }
    // Within the estimate's error of 0 is reported as 0 (extrapolation leaves 1e-13 where the limit is 0).
    const double v = std::abs(numeric.value) <= std::max(1e-10, numeric.error) ? 0.0 : numeric.value;
    if (log)
        log->add("Estimate numerically", lim_g + " \\approx " + utils::format_number(v),
                 "no rule applies; the values approaching the point are extrapolated (Richardson)");
    return {b::num(v), v, false, "numerical extrapolation"};
}

// Whether f is defined anywhere close to a on the side s: sqrt(x) isn't, to the left of 0.
bool defined_beside(const core::Expression& f, const std::string& var, double a, int s) {
    for (double h = 1e-2; h > 1e-9; h /= 10) {
        try {
            if (!std::isnan(value_at(f, var, a + s * h * std::max(1.0, std::abs(a))))) return true;
        } catch (const std::exception&) {
        }
    }
    return false;
}

void require_closed(const core::Expression& f, const std::string& var, const core::Expression* point) {
    for (const auto& v : core::free_variables(f))
        if (v != var) throw std::invalid_argument("limit: the function has another free variable, " + v);
    if (point && !core::free_variables(*point).empty())
        throw std::invalid_argument("limit: the point must be a closed expression, got " + point->toString());
}

double point_value(const core::Expression& point) {
    try {
        return core::evaluate_real(point);
    } catch (const std::exception& e) {
        throw std::invalid_argument(std::string("limit: the point can't be evaluated: ") + e.what());
    }
}

// At ±∞: x = ±1/t with t → 0⁺, which is a limit at 0 from the right.
ExprPtr at_infinity(const core::Expression& f, const std::string& var, double sign) {
    core::Substitution s;
    ExprPtr reciprocal = b::div(b::num(1), b::var(var));
    s.bind(var, sign > 0 ? *reciprocal : *b::neg(std::move(reciprocal)));
    return s.apply(f);
}
} // namespace

LimitResult limit(const core::Expression& f, const std::string& var, const core::Expression& point, Side side,
                  core::StepLog* log) {
    require_closed(f, var, &point);
    const double a = point_value(point);
    if (std::isnan(a)) throw std::invalid_argument("limit: the point is not a number");
    if (std::isinf(a)) {
        const ExprPtr g = at_infinity(f, var, a);
        Sided r = one_side(f, var, point, a, a > 0 ? 1 : -1, g.get(), log);
        return {std::move(r.value), r.numeric, r.exact, r.method};
    }
    const bool on_left = defined_beside(f, var, a, -1), on_right = defined_beside(f, var, a, 1);
    if (!on_left && !on_right) throw std::domain_error("limit: the function isn't defined near the point");
    if ((side == Side::Left && !on_left) || (side == Side::Right && !on_right))
        throw std::domain_error("limit: the function isn't defined on that side of the point");
    if (side == Side::Both && on_left != on_right) {   // at an end of the domain, the limit is the one from inside it
        side = on_right ? Side::Right : Side::Left;
        if (log)
            log->add(std::string("Approach from the ") + (on_right ? "right" : "left"), "", "the function isn't defined on the other side");
    }
    if (side != Side::Both) {
        Sided r = one_side(f, var, point, a, side == Side::Right ? 1 : -1, nullptr, log);
        return {std::move(r.value), r.numeric, r.exact, r.method};
    }
    // Two-sided: the steps are shown once, without a side; the other side is computed silently and compared.
    Sided right = one_side(f, var, point, a, 1, nullptr, log, false), left = one_side(f, var, point, a, -1);
    const bool same = std::isinf(left.numeric) || std::isinf(right.numeric)
                          ? left.numeric == right.numeric
                          : std::abs(left.numeric - right.numeric) <= 1e-6 * std::max(1.0, std::abs(right.numeric));
    if (!same)
        throw std::domain_error("limit: the one-sided limits differ (from the left " + describe(left.numeric) +
                                ", from the right " + describe(right.numeric) + ")");
    if (log) log->add("Check both sides", "", "the limits from the left and from the right agree");
    Sided& pick = right.exact || !left.exact ? right : left;
    return {std::move(pick.value), pick.numeric, pick.exact, pick.method};
}

double numeric_limit(const core::Expression& f, const std::string& var, double point, Side side) {
    require_closed(f, var, nullptr);
    if (std::isnan(point)) throw std::invalid_argument("numeric_limit: the point is not a number");
    auto one = [&](int s) {
        const Estimate e = std::isinf(point) ? estimate(f, var, point, point > 0 ? 1 : -1) : estimate(f, var, point, s);
        if (!confident(e)) throw std::domain_error("numeric_limit: the values don't settle to a limit");
        return e.value;
    };
    if (std::isinf(point) || side != Side::Both) return one(side == Side::Left ? -1 : 1);
    const double l = one(-1), r = one(1);
    const bool same = std::isinf(l) || std::isinf(r) ? l == r : std::abs(l - r) <= 1e-6 * std::max(1.0, std::abs(r));
    if (!same) throw std::domain_error("numeric_limit: the one-sided limits differ (" + describe(l) + ", " + describe(r) + ")");
    return r;
}

} // namespace calculus
} // namespace cppmath
