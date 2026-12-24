#pragma once
#include "cppmath/core/Expression.hpp"
#include "cppmath/core/Steps.hpp"
#include <string>

namespace cppmath {
namespace calculus {

/**
 * @brief An antiderivative F of f with respect to `var` (dF/dvar = f), without the constant of integration.
 *
 * Tried in order, recursively:
 *  1. **Linearity:** sums, differences, negation and factors free of `var` come out of the integral.
 *  2. **A table** for an argument u that is linear in var (`a*x + b`), divided by a = du/dx: u^n (n ≠ −1), 1/u,
 *     c^u, exp, sin, cos, tan, sqrt, log, 1/(1 + u^2) → atan, 1/sqrt(1 − u^2) → asin, 1/cos(u)^2 → tan; abs(u); and sin(u)^2, cos(u)^2, tan(u)^2 by an identity.
 *  3. **Rational functions** with rational coefficients: polynomial division, then partial fractions over the
 *     factorisation of the denominator over ℚ. Linear factors (any power) give logarithms and powers; quadratic
 *     factors (to the first power) give a logarithm and an arctangent, or two logarithms when they split over ℝ.
 *  4. **Substitution** (derivative-divides): f = g(u) u' for a subterm u, as in 2x cos(x^2) or exp(x)/(1 + exp(x)).
 *  5. **By parts** for a polynomial times exp, sin or cos of a linear argument (x e^x), and a polynomial times
 *     log, asin, acos or atan of a linear argument.
 *
 * `log` is the natural logarithm, and 1/x integrates to log(abs(x)). The result is simplified.
 * @code
 *   calculus::antiderivative(*parser.parse("x * exp(x)"), "x");   // x * exp(x) - exp(x)
 * @endcode
 * @param steps if not null, the rule used at each level is recorded here (term by term, constant out, the table,
 *        partial fractions, the substitution u = ..., by parts with u and dv), with attempts that failed left out.
 * @throws std::invalid_argument if no rule applies (e^(x^2) has no elementary antiderivative), or for a repeated
 *         irreducible quadratic factor in a denominator, which is not supported yet.
 */
core::ExprPtr antiderivative(const core::Expression& f, const std::string& var, core::StepLog* steps = nullptr);

/** @brief A definite integral and how it was found. */
struct IntegralResult {
    core::ExprPtr value;   ///< the integral: exact (`2`, `pi / 4`, `1 - exp(-1)`), or a number if only numerical
    double numeric = 0;    ///< its value as a double
    double error = 0;      ///< the quadrature's error estimate (also for an exact value, as the check's precision)
    bool exact = false;    ///< whether `value` is exact
    std::string method;    ///< "antiderivative, checked by quadrature" or "numerical (Gauss-Kronrod)"
};

/**
 * @brief ∫ₐᵇ f d(var), exactly where possible: the bounds may be closed expressions (`pi`, `1/2`) or `inf` / `-inf`.
 *
 *  1. **Exactly:** F = `antiderivative(f, var)`, and the integral is lim F at b (from below) minus lim F at a (from
 *     above), by `calculus::limit`. The limits handle infinite bounds and integrable singularities at the ends
 *     (∫₀¹ dx/√x = 2).
 *  2. **Numerically:** adaptive Gauss–Kronrod (`numerics::integrate`), always, as a check: an exact value is kept only
 *     if the quadrature agrees. The fundamental theorem needs F continuous on [a, b], and a singularity inside the
 *     interval breaks that silently (it would give ∫₋₁¹ dx/x² = −2).
 *  3. **Otherwise** the numerical value is the answer (`exact = false`), as for e^(−x²).
 *
 * **Symbolic bounds or parameters** (∫₀ˣ sin t dt = 1 − cos x, ∫₀¹ a t dt = a/2): F(b) − F(a) by substitution, which
 * is the fundamental theorem of calculus. Nothing can be checked numerically then, so the answer holds where f is
 * continuous between the bounds; `numeric` is NaN unless the value is a number.
 * @code
 *   definite_integral(*parse("x * exp(-x)"), "x", *parse("0"), *parse("inf")).value;   // 1
 * @endcode
 * @param steps if not null: the antiderivative's steps, the evaluation at the bounds and the numerical check.
 * @throws std::invalid_argument if the bounds or f have other symbols and no antiderivative is found, or a bound is
 *         infinite; std::domain_error if the integral diverges (an infinite limit of F, or a quadrature that doesn't converge,
 *         as for ∫₋₁¹ dx/x²).
 */
IntegralResult definite_integral(const core::Expression& f, const std::string& var, const core::Expression& a,
                                 const core::Expression& b, core::StepLog* steps = nullptr);

/**
 * @brief The double integral ∫_{ax}^{bx} ∫_{ay}^{by} f dy dx over a rectangle.
 *
 * Exactly as iterated integrals when the bounds are finite and an antiderivative exists at each step (the inner one
 * in y, with x as a parameter); always numerically as well (`numerics::integrate2d`), as a check and fallback, as for
 * `definite_integral`. Infinite bounds are handled numerically.
 * @throws std::invalid_argument if f has a free variable other than x and y, or a bound is not closed;
 *         std::domain_error if the integral diverges.
 */
IntegralResult double_integral(const core::Expression& f, const std::string& x, const core::Expression& ax,
                               const core::Expression& bx, const std::string& y, const core::Expression& ay,
                               const core::Expression& by);

} // namespace calculus
} // namespace cppmath
