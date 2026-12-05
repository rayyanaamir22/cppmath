#pragma once
#include "cppmath/core/Expression.hpp"
#include <string>

namespace cppmath {
namespace calculus {

/**
 * @brief An antiderivative F of f with respect to `var` (dF/dvar = f), without the constant of integration.
 *
 * Tried in order, recursively:
 *  1. **Linearity:** sums, differences, negation and factors free of `var` come out of the integral.
 *  2. **A table** for an argument u that is linear in var (`a*x + b`), divided by a = du/dx: u^n (n ≠ −1), 1/u,
 *     c^u, exp, sin, cos, tan, sqrt, log, 1/(1 + u^2) → atan, 1/sqrt(1 − u^2) → asin, 1/cos(u)^2 → tan.
 *  3. **Rational functions** with rational coefficients: polynomial division, then partial fractions over the
 *     factorisation of the denominator over ℚ. Linear factors (any power) give logarithms and powers; quadratic
 *     factors (to the first power) give a logarithm and an arctangent, or two logarithms when they split over ℝ.
 *  4. **Substitution** (derivative-divides): f = g(u) u' for a subterm u, as in 2x cos(x^2) or exp(x)/(1 + exp(x)).
 *  5. **By parts** for a polynomial times exp, sin or cos of a linear argument (x e^x), and a polynomial times
 *     log of a linear argument.
 *
 * `log` is the natural logarithm, and 1/x integrates to log(abs(x)). The result is simplified.
 * @code
 *   calculus::antiderivative(*parser.parse("x * exp(x)"), "x");   // x * exp(x) - exp(x)
 * @endcode
 * @throws std::invalid_argument if no rule applies (e^(x^2) has no elementary antiderivative), or for a repeated
 *         irreducible quadratic factor in a denominator, which is not supported yet.
 */
core::ExprPtr antiderivative(const core::Expression& f, const std::string& var);

} // namespace calculus
} // namespace cppmath
