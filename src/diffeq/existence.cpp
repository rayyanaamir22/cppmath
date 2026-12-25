/**
 * @file existence.cpp
 * @brief The hypotheses of Picard–Lindelöf and Peano, checked numerically on a rectangle.
 */
#include "cppmath/diffeq/existence.hpp"
#include "cppmath/algebra/expression.hpp"
#include "cppmath/calculus/continuity.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Substitution.hpp"
#include <algorithm>
#include <cstdio>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace cppmath {
namespace diffeq {

namespace {
std::optional<double> at(const core::Expression& f, const std::string& x, double xv, const std::string& y, double yv) {
    core::Environment<double> env;
    env.bind(x, xv);
    env.bind(y, yv);
    try {
        const double v = core::evaluate_real(f, env);
        if (std::isfinite(v)) return v;
    } catch (const std::exception&) {
    }
    return std::nullopt;
}

// The maximum of |g| on the rectangle, or nothing if g is undefined or not finite somewhere it is checked: a grid,
// and the two lines through the centre, where calculus::discontinuities looks between the samples too.
std::optional<double> bound_on(const core::Expression& g, const std::string& x, const std::string& y, double x0, double y0,
                               double a, double b) {
    double most = 0;
    const int n = 20;
    for (int i = 0; i <= n; ++i)
        for (int j = 0; j <= n; ++j) {
            const auto v = at(g, x, x0 - a + 2 * a * i / n, y, y0 - b + 2 * b * j / n);
            if (!v) return std::nullopt;
            most = std::max(most, std::fabs(*v));
        }
    auto line = [&](const std::string& fixed, double value, const std::string& free, double lo, double hi) {
        core::Substitution s;
        s.bind(fixed, *core::build::num(value));   // num writes a negative value as a negation
        const core::ExprPtr restricted = s.apply(g);
        try {
            return calculus::continuous_on(*restricted, free, lo, hi);
        } catch (const std::exception&) {
            return false;
        }
    };
    if (!line(x, x0, y, y0 - b, y0 + b) || !line(y, y0, x, x0 - a, x0 + a)) return std::nullopt;
    return most;
}

// A number to 4 significant digits, for the sentence: 0.09091, not 0.09090909090909091.
std::string brief(double v) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.4g", v);
    return buf;
}

double number(const core::Expression& e, const char* what) {
    if (!core::free_variables(e).empty()) throw std::invalid_argument(std::string("existence_uniqueness: ") + what + " must be a number");
    return core::evaluate_real(e);
}
} // namespace

ExistenceReport existence_uniqueness(const Problem& problem) {
    const Ode& ode = problem.ode;
    if (ode.order != 1) throw std::invalid_argument("existence_uniqueness: only first-order equations are handled");
    if (problem.conditions.size() != 1 || problem.conditions[0].derivative != 0)
        throw std::invalid_argument("existence_uniqueness: needs one initial condition y(x0) = y0");
    const core::ExprPtr f = ode.highest_derivative();   // throws if not solved for y'
    const std::string& x = ode.independent;
    const std::string& y = ode.dependent;
    ExistenceReport r;
    r.x0 = number(*problem.conditions[0].at, "the initial point");
    r.y0 = number(*problem.conditions[0].value, "the initial value");
    const core::ExprPtr fy = calculus::differentiate(*f, y);

    // Linear in y: f = p(x) y + q(x). Then the solution is unique wherever p and q are continuous.
    try {
        const auto c = algebra::polynomial_coefficients(*f, y);
        if (c.size() <= 2) {
            r.linear = true;
            const double window = 100;
            r.from = -std::numeric_limits<double>::infinity();
            r.to = std::numeric_limits<double>::infinity();
            for (const auto& k : c)
                for (const auto& d : calculus::discontinuities(*k, x, r.x0 - window, r.x0 + window)) {
                    if (d.to < r.x0) r.from = std::max(r.from, d.to);
                    else if (d.from > r.x0) r.to = std::min(r.to, d.from);
                    else r.from = r.to = r.x0;   // p or q is not continuous at x0 itself
                }
        }
    } catch (const std::invalid_argument&) {   // not polynomial in y
    }

    for (double size : {1.0, 0.5, 0.25, 0.1, 0.05, 0.01}) {
        const auto m = bound_on(*f, x, y, r.x0, r.y0, size, size);
        if (!m) continue;   // f is not continuous on this rectangle: try a smaller one
        r.a = r.b = size;
        r.bound = *m;
        r.h = *m > 0 ? std::min(size, size / *m) : size;
        const auto l = bound_on(*fy, x, y, r.x0, r.y0, size, size);
        if (l) {
            r.verdict = Verdict::Unique;
            r.lipschitz = *l;
            r.reason = "f and ∂f/∂y are continuous on the rectangle |x - " + brief(r.x0) + "| <= " +
                       brief(size) + ", |y - " + brief(r.y0) + "| <= " + brief(size) +
                       " (|f| <= " + brief(*m) + ", |∂f/∂y| <= " + brief(*l) +
                       "), so by Picard–Lindelöf there is exactly one solution for |x - " + brief(r.x0) +
                       "| <= " + brief(r.h);
        } else {
            r.verdict = Verdict::Exists;
            r.reason = "f is continuous near the initial point, but ∂f/∂y is not bounded there (f is not Lipschitz in y), "
                       "so by Peano a solution exists for |x - " + brief(r.x0) + "| <= " +
                       brief(r.h) + ", but it need not be unique";
        }
        if (r.linear && r.verdict == Verdict::Unique && r.from < r.to) {
            auto end = [](double v) { return std::isinf(v) ? std::string(v < 0 ? "-inf" : "inf") : brief(v); };
            r.reason += "; the equation is linear, so the solution is unique on all of (" + end(r.from) + ", " + end(r.to) + ")";
        }
        return r;
    }
    r.reason = "f is not defined, or not continuous, on any rectangle around the initial point, so neither "
               "Picard–Lindelöf nor Peano applies";
    return r;
}

} // namespace diffeq
} // namespace cppmath
