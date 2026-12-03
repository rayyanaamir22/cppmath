#pragma once
#include "cppmath/algebra/polynomial.hpp"
#include "cppmath/core/Rational.hpp"
#include "cppmath/number_theory/big_rational.hpp"
#include <utility>
#include <vector>

/**
 * @brief Factoring polynomials with rational coefficients into irreducibles over ℚ.
 */
namespace cppmath {
namespace algebra {

/// A polynomial with exact rational coefficients of any size.
using RationalPolynomial = Polynomial<number_theory::BigRational>;

/**
 * @brief A factorisation f = unit * g_1^(m_1) * g_2^(m_2) * ... over ℚ.
 *
 * Each g_i is irreducible over ℚ and normalised: integer coefficients with no common factor, and a positive leading
 * coefficient. That makes the factorisation unique (Gauss's lemma: such a polynomial is irreducible over ℚ exactly
 * when it is irreducible over ℤ).
 */
struct RationalFactorization {
    number_theory::BigRational unit;                          ///< the constant in front
    std::vector<std::pair<RationalPolynomial, unsigned>> factors;  ///< (g_i, m_i), by degree, then multiplicity, then coefficients from the constant term up
};

/**
 * @brief The factorisation of f into irreducibles over ℚ, by Zassenhaus's algorithm.
 *
 * 1. Square-free factorisation over ℚ, so each part has no repeated factor.
 * 2. Each part is scaled to integer coefficients and factored modulo a prime p that keeps it square-free
 *    (`factor` over F_p).
 * 3. Hensel's lemma lifts that factorisation to one modulo p^k, with p^k above twice Mignotte's bound
 *    |lc| 2^n |f|_1 on the coefficients of any factor over ℤ.
 * 4. Products of subsets of the lifted factors, smallest first, are tried as true factors by exact division.
 *
 * Step 4 can take time exponential in the number of factors modulo p (as for x^4 + 1, which is irreducible over ℚ
 * but splits modulo every prime); polynomials from coursework are far from that.
 * @throws std::invalid_argument if f is zero.
 */
RationalFactorization factor_rational(const RationalPolynomial& f);

/** @brief `factor_rational` for coefficients given as `core::Rational`. @throws std::invalid_argument if f is zero. */
RationalFactorization factor_rational(const Polynomial<core::Rational>& f);

/**
 * @brief Whether f is irreducible over ℚ: of degree at least 1, and not a product of two of lower degree.
 * @throws std::invalid_argument if f is zero.
 */
bool is_irreducible_rational(const RationalPolynomial& f);

/** @brief f with its coefficients as `BigRational`s. */
RationalPolynomial to_big_rational(const Polynomial<core::Rational>& f);

} // namespace algebra
} // namespace cppmath
