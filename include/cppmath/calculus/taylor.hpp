#pragma once
#include "cppmath/algebra/polynomial.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/number_theory/big_rational.hpp"
#include <string>
#include <vector>

/**
 * @brief Taylor polynomials: f(x) ≈ Σ_{k=0}^{n} f⁽ᵏ⁾(a) / k! · (x − a)ᵏ.
 *
 * The coefficients are exact expressions: each derivative is taken symbolically (`differentiate`, with like terms
 * combined so the trees stay small), the point is substituted, and the result simplified, so cos at 0 gives 1, and
 * sin about pi/6 gives 1/2 and sqrt(3)/2.
 * @code
 *   taylor(*parse("exp(x)"), "x", *parse("0"), 4);    // 1 + x + x ^ 2 / 2 + x ^ 3 / 6 + x ^ 4 / 24
 *   taylor(*parse("log(x)"), "x", *parse("1"), 3);    // (x - 1) - (x - 1) ^ 2 / 2 + (x - 1) ^ 3 / 3
 * @endcode
 */
namespace cppmath {
namespace calculus {

/**
 * @brief The Taylor coefficients c_k = f⁽ᵏ⁾(a) / k! for k = 0..n, simplified.
 *
 * Other variables in f or in a stay symbolic (the coefficients of exp(t x) in x are tᵏ / k!).
 * @throws std::invalid_argument as `differentiate`; std::domain_error if a coefficient with no free variables can't be
 *         evaluated to a finite number (f or a derivative isn't defined at a: sqrt(x) or 1/x about 0).
 */
std::vector<core::ExprPtr> taylor_coefficients(const core::Expression& f, const std::string& var,
                                               const core::Expression& point, unsigned n,
                                               const DerivativeRules& rules = DerivativeRules::standard());

/**
 * @brief The Taylor polynomial of degree n about `point`, as an expression in increasing powers of (var − point)
 *        (of var itself when the point is 0); zero terms are left out.
 * @throws as `taylor_coefficients`.
 */
core::ExprPtr taylor(const core::Expression& f, const std::string& var, const core::Expression& point, unsigned n,
                     const DerivativeRules& rules = DerivativeRules::standard());

/**
 * @brief The Taylor polynomial as an exact polynomial in t = var − point: coefficient k of the result is c_k.
 *
 * For exact work on series (multiplying, composing, Padé approximants) with `algebra::Polynomial`.
 * @throws as `taylor_coefficients`, and std::invalid_argument if a coefficient is not rational (sin about 1 has
 *         sin(1); exp about 0 is fine).
 */
algebra::Polynomial<number_theory::BigRational> taylor_polynomial(
    const core::Expression& f, const std::string& var, const core::Expression& point, unsigned n,
    const DerivativeRules& rules = DerivativeRules::standard());

} // namespace calculus
} // namespace cppmath
