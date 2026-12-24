#pragma once
#include "cppmath/algebra/polynomial.hpp"
#include "cppmath/number_theory/big_rational.hpp"
#include "cppmath/core/Expression.hpp"
#include <string>
#include <vector>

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
 * @brief An exact rational as an expression: `3`, `(1 / 3)`, `(-(2 / 5))`.
 *
 * Integers beyond 2^53, which a double constant can't hold exactly, are written in base 10^15:
 * `d1 * 10 ^ 15 + d0`.
 */
core::ExprPtr to_expression(const number_theory::BigRational& q);

/**
 * @brief The square root of a non-negative rational, simplified: sqrt(3/4) is sqrt(3) / 2, sqrt(8) is 2 * sqrt(2),
 *        and sqrt(9/4) is 3/2.
 *
 * Square factors are found by trial division up to 10^4, so a huge square factor may stay under the root (the value
 * is still right). @throws std::invalid_argument if q is negative.
 */
core::ExprPtr sqrt_expression(const number_theory::BigRational& q);

/**
 * @brief A polynomial with exact rational coefficients as an expression, highest degree first: `2 * x ^ 2 - x / 3 + 1`
 *        (`0` for the zero polynomial). `to_rational_polynomial` reads it back.
 */
core::ExprPtr to_expression(const Polynomial<number_theory::BigRational>& p, const std::string& var);

/**
 * @brief Rewrite `expr` as a polynomial in `var`, combining like terms: `x*x + 2*x*x` becomes `(3 * (x ^ 2))`.
 *
 * Unlike `from_expression` the coefficients may contain other variables: `a*x + b*x` becomes
 * `((a + b) * x)`. Coefficients are tidied with `core::simplify`. The result is equal to `expr`
 * wherever `expr` is defined.
 * @throws std::invalid_argument if `expr` is not a polynomial in `var` (as for `from_expression`).
 */
core::ExprPtr collect(const core::Expression& expr, const std::string& var);

/**
 * @brief The coefficients of `expr` as a polynomial in `var`, lowest degree first: `a x^2 + b x + c` gives c, b, a.
 *
 * The coefficients are expressions free of `var` and may hold other symbols, as in `collect`; each is tidied with
 * `core::simplify`. A coefficient that is zero in disguise (`a b - b a`) is kept as written, so the last one is
 * nonzero only as far as `simplify` can tell. The zero polynomial has no coefficients.
 * @throws std::invalid_argument if `expr` is not a polynomial in `var` (as for `from_expression`).
 */
std::vector<core::ExprPtr> polynomial_coefficients(const core::Expression& expr, const std::string& var);

/**
 * @brief The exact rational value of an expression without variables: `1/3 + 0.5` is 5/6.
 *
 * Numerals are read as the decimals they are written as (0.1 is 1/10, not the nearest double), and the operations are
 * `+ - * /`, negation and integer powers.
 * @throws std::invalid_argument if the expression has a variable, an irrational part (`pi`, `sqrt(2)`, `sin(1)`), a
 *         non-integer exponent, or a division by zero.
 */
number_theory::BigRational exact_value(const core::Expression& expr);

/**
 * @brief Read `expr` as a polynomial in `var` with exact rational coefficients: `x^2/3 - 0.5` is (1/3) x² - 1/2.
 *
 * The same rules as `from_expression`, with every constant evaluated by `exact_value`.
 * @throws std::invalid_argument if `expr` is not such a polynomial, including when a coefficient is irrational.
 */
Polynomial<number_theory::BigRational> to_rational_polynomial(const core::Expression& expr, const std::string& var);

/** @brief A quotient of polynomials with exact coefficients, N(x) / D(x), in lowest terms with D monic. */
struct RationalFunction {
    Polynomial<number_theory::BigRational> numerator;    ///< N
    Polynomial<number_theory::BigRational> denominator;  ///< D, never zero
};

/**
 * @brief Read `expr` as a rational function of `var` with exact coefficients: `1/x - 5` is (1 - 5x) / x.
 *
 * Allows `+ - * /` and integer powers (negative ones too) of such functions, with rational constants. The result is
 * reduced, so a common factor such as the x - 1 in (x² - 1)/(x - 1) is cancelled.
 * @throws std::invalid_argument if `expr` is not such a function, or divides by the zero polynomial.
 */
RationalFunction to_rational_function(const core::Expression& expr, const std::string& var);

/** @brief An expression a_1 x_1 + ... + a_n x_n + c with exact coefficients, linear in the variables x_i. */
struct LinearForm {
    std::vector<number_theory::BigRational> coefficients;  ///< a_i, in the order the variables were given
    number_theory::BigRational constant;                   ///< c
};

/**
 * @brief Read `expr` as linear in `vars`: `2x - y/3 + 1` in (x, y) is 2x - (1/3)y + 1.
 *
 * Allows sums, differences, negation, products where at most one side contains a variable, and division by a
 * constant. The coefficients must be rational.
 * @throws std::invalid_argument if `expr` is not linear in `vars` (x*y, x^2, sin(x)), contains another variable, or
 *         has an irrational coefficient.
 */
LinearForm linear_coefficients(const core::Expression& expr, const std::vector<std::string>& vars);

} // namespace algebra
} // namespace cppmath
