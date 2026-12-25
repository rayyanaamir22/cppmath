/**
 * @file continuity.cpp
 * @brief Where an expression is not continuous: its domain conditions, and where they fail.
 */
#include "cppmath/calculus/continuity.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Bind.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/numerics/root.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <optional>
#include <stdexcept>

namespace cppmath {
namespace calculus {

namespace b = core::build;

namespace {
enum class Need { NonZero, Positive, NonNegative };

struct Condition {
    core::ExprPtr g;
    Need need;
    std::string reason;
};

std::optional<double> constant_value(const core::Expression& e) {
    if (!core::free_variables(e).empty()) return std::nullopt;
    try {
        return core::evaluate_real(e);
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

// The conditions for e (in var) to be defined, from the operators in its tree.
void collect(const core::Expression& e, const std::string& var, std::vector<Condition>& out) {
    if (!core::contains_variable(e, var)) return;
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return;   // a variable, or a binder (treated as continuous where it can be evaluated)
    for (const auto& k : a->args()) collect(*k, var, out);
    const std::string& op = a->op().name();
    const auto& k = a->args();
    if (op == "div" && core::contains_variable(*k[1], var)) out.push_back({k[1]->clone(), Need::NonZero, "a denominator is 0"});
    if (op == "log") out.push_back({k[0]->clone(), Need::Positive, "the logarithm of a non-positive number"});
    if (op == "sqrt") out.push_back({k[0]->clone(), Need::NonNegative, "the square root of a negative number"});
    if (op == "tan") out.push_back({b::cos(k[0]->clone()), Need::NonZero, "tan has a pole (cos is 0)"});
    if (op == "asin" || op == "acos") {
        out.push_back({b::sub(b::num(1), k[0]->clone()), Need::NonNegative, op + " of a number above 1"});
        out.push_back({b::add(b::num(1), k[0]->clone()), Need::NonNegative, op + " of a number below -1"});
    }
    if (op == "pow" && core::contains_variable(*k[0], var)) {
        const auto w = constant_value(*k[1]);
        if (!w) out.push_back({k[0]->clone(), Need::Positive, "a power with a variable exponent needs a positive base"});
        else if (*w == std::floor(*w)) {
            if (*w < 0) out.push_back({k[0]->clone(), Need::NonZero, "a negative power of 0"});
        } else {
            out.push_back({k[0]->clone(), *w < 0 ? Need::Positive : Need::NonNegative, "a fractional power of a negative number"});
        }
    }
    if (op == "pow" && !core::contains_variable(*k[0], var)) {   // c^u: c > 0 is continuous; otherwise u must be an integer
        const auto c = constant_value(*k[0]);
        if (c && *c <= 0) out.push_back({b::num(-1), Need::Positive, "a power of a non-positive base with a variable exponent"});
    }
}

double value(const core::Expression& g, const std::string& var, double x) {
    core::Environment<double> env;
    env.bind(var, x);
    return core::evaluate_real(g, env);
}

// The zeros of g on [a, b]: sign changes refined by Brent, and touching zeros found by minimising |g| near small samples.
std::vector<double> zeros(const core::Expression& g, const std::string& var, double a, double b) {
    const int n = 2000;
    std::vector<double> xs(n + 1), ys(n + 1);
    double scale = 0;
    for (int i = 0; i <= n; ++i) {
        xs[i] = a + (b - a) * i / n;
        try {
            ys[i] = value(g, var, xs[i]);
        } catch (const std::exception&) {
            ys[i] = std::nan("");   // undefined there: an inner condition says why
        }
        if (std::isfinite(ys[i])) scale = std::max(scale, std::fabs(ys[i]));
    }
    std::vector<double> out;
    auto f = [&](double x) { return value(g, var, x); };
    for (int i = 0; i <= n; ++i) {
        if (!std::isfinite(ys[i])) continue;
        if (ys[i] == 0) {
            out.push_back(xs[i]);
            continue;
        }
        if (i < n && std::isfinite(ys[i + 1]) && ys[i + 1] != 0 && (ys[i] < 0) != (ys[i + 1] < 0)) {
            try {
                out.push_back(numerics::brent(f, xs[i], xs[i + 1]));
            } catch (const std::exception&) {
            }
        }
        // a local minimum of |g| that may touch 0 without a sign change (x² at 0)
        if (i > 0 && i < n && std::isfinite(ys[i - 1]) && std::isfinite(ys[i + 1]) && std::fabs(ys[i]) <= std::fabs(ys[i - 1]) &&
            std::fabs(ys[i]) <= std::fabs(ys[i + 1]) && (ys[i - 1] < 0) == (ys[i] < 0) && (ys[i + 1] < 0) == (ys[i] < 0)) {
            double lo = xs[i - 1], hi = xs[i + 1];
            for (int it = 0; it < 100; ++it) {   // golden-section search for the minimum of |g|
                const double m1 = lo + (hi - lo) * 0.381966, m2 = hi - (hi - lo) * 0.381966;
                double f1, f2;
                try {
                    f1 = std::fabs(f(m1));
                    f2 = std::fabs(f(m2));
                } catch (const std::exception&) {
                    break;
                }
                if (f1 < f2) hi = m2;
                else lo = m1;
            }
            const double x = (lo + hi) / 2;
            try {
                if (std::fabs(f(x)) <= 1e-9 * std::max(1.0, scale)) out.push_back(x);
            } catch (const std::exception&) {
            }
        }
    }
    std::sort(out.begin(), out.end());
    std::vector<double> distinct;   // merge the same zero found twice
    for (double x : out)
        if (distinct.empty() || std::fabs(x - distinct.back()) > 1e-9 * std::max(1.0, std::fabs(x))) distinct.push_back(x);
    return distinct;
}

// Where g fails the condition on [a, b], as points (NonZero, or Positive at a touching zero) and intervals.
void failures(const Condition& c, const std::string& var, double a, double b, std::vector<Discontinuity>& out) {
    const std::vector<double> z = zeros(*c.g, var, a, b);
    if (c.need == Need::NonZero) {
        for (double x : z) out.push_back({x, x, c.reason});
        return;
    }
    // Between consecutive zeros (and the ends) g has one sign: test it in the middle.
    std::vector<double> cuts{a};
    for (double x : z)
        if (x > a && x < b) cuts.push_back(x);
    cuts.push_back(b);
    for (std::size_t i = 0; i + 1 < cuts.size(); ++i) {
        const double mid = (cuts[i] + cuts[i + 1]) / 2;
        double v;
        try {
            v = value(*c.g, var, mid);
        } catch (const std::exception&) {
            continue;
        }
        if (v < 0) out.push_back({cuts[i], cuts[i + 1], c.reason});
    }
    if (c.need == Need::Positive)   // and the zeros themselves
        for (double x : z) out.push_back({x, x, c.reason});
}
} // namespace

std::vector<Discontinuity> discontinuities(const core::Expression& f, const std::string& var, double a, double b) {
    if (a > b) throw std::invalid_argument("discontinuities: the interval is empty (a > b)");
    for (const auto& v : core::free_variables(f))
        if (v != var) throw std::invalid_argument("discontinuities: the function has another free variable, " + v);
    std::vector<Condition> conditions;
    collect(f, var, conditions);
    std::vector<Discontinuity> out;
    for (const auto& c : conditions) failures(c, var, a, b, out);
    // if(c, p, q) jumps where c switches and p and q differ: the zeros of lhs - rhs of a comparison
    std::function<void(const core::Expression&)> jumps = [&](const core::Expression& e) {
        auto* ap = dynamic_cast<const core::Apply*>(&e);
        if (!ap) return;
        for (const auto& k : ap->args()) jumps(*k);
        if (ap->op().name() != "if") return;
        auto* cmp = dynamic_cast<const core::Apply*>(ap->args()[0].get());
        if (!cmp || cmp->args().size() != 2) return;
        const core::ExprPtr diff = b::sub(cmp->args()[0]->clone(), cmp->args()[1]->clone());
        for (double x : zeros(*diff, var, a, b)) {
            try {
                if (std::fabs(value(*ap->args()[1], var, x) - value(*ap->args()[2], var, x)) > 1e-9)
                    out.push_back({x, x, "a piecewise definition jumps"});
            } catch (const std::exception&) {
                out.push_back({x, x, "a piecewise definition jumps"});
            }
        }
    };
    jumps(f);
    std::sort(out.begin(), out.end(), [](const Discontinuity& p, const Discontinuity& q) { return p.from < q.from; });
    std::vector<Discontinuity> merged;   // drop points inside intervals already reported, and repeats
    for (const auto& d : out) {
        if (!merged.empty() && d.from <= merged.back().to + 1e-12 * std::max(1.0, std::fabs(d.from)) &&
            (d.is_point() || merged.back().to >= d.to)) {
            merged.back().to = std::max(merged.back().to, d.to);
            continue;
        }
        merged.push_back(d);
    }
    return merged;
}

bool continuous_on(const core::Expression& f, const std::string& var, double a, double b) {
    return discontinuities(f, var, a, b).empty();
}

} // namespace calculus
} // namespace cppmath
