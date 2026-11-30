#pragma once
#include "cppmath/algebra/polynomial.hpp"
#include "cppmath/core/Expression.hpp"
#include <string>

/**
 * @brief Conversions between polynomials and core expressions.
 */
namespace cppmath {
namespace algebra {

/**
 * @brief Read `expr` as a polynomial in the Real variable `var`, with numeric coefficients.
 *
 * Handles + - * and negation of polynomials, division by a constant, and powers with a constant
 * non-negative integer exponent (at most 1000). Any part that doesn't contain `var` is evaluated as a
 * constant, so `sin(1) * x` and `sum(i, 1, 3, i) * x` are polynomials in x.
 * @throws std::invalid_argument if `expr` is not such a polynomial, has another free variable, or
 *         contains a constant that can't be evaluated (such as 1/0).
 */
Polynomial<double> from_expression(const core::Expression& expr, const std::string& var);

/**
 * @brief The expression c_n var^n + ... + c_0, highest degree first (`0` for the zero polynomial).
 *
 * `from_expression(*to_expression(p, v), v)` is p.
 * @throws std::invalid_argument if a coefficient is not finite, or `var` is not a valid variable name.
 */
core::ExprPtr to_expression(const Polynomial<double>& p, const std::string& var);

/**
 * @brief Rewrite `expr` as a polynomial in `var`, combining like terms: `x*x + 2*x*x` becomes `(3 * (x ^ 2))`.
 *
 * Unlike `from_expression` the coefficients may contain other variables: `a*x + b*x` becomes
 * `((a + b) * x)`. Coefficients are tidied with `core::simplify`. The result is equal to `expr`
 * wherever `expr` is defined.
 * @throws std::invalid_argument if `expr` is not a polynomial in `var` (as for `from_expression`).
 */
core::ExprPtr collect(const core::Expression& expr, const std::string& var);

} // namespace algebra
} // namespace cppmath
