#pragma once
#include "cppmath/algebra/factor_rational.hpp"
#include "cppmath/algebra/polynomial.hpp"
#include <stdexcept>
#include <utility>
#include <vector>

/**
 * @brief Divisibility in polynomial rings: irreducible and prime polynomials, coprimality and Bézout's identity, and
 *        factoring over ℝ.
 *
 * Definitions, in a ring R[x]:
 * - A **unit** has an inverse. Over a field F the units of F[x] are the nonzero constants; in ℤ[x] they are ±1.
 * - p is **irreducible** if it is neither 0 nor a unit, and p = a b forces a or b to be a unit.
 * - p is **prime** if it is neither 0 nor a unit, and p | a b forces p | a or p | b.
 * - a and b are **coprime** if their only common divisors are units: gcd(a, b) = 1.
 *
 * F[x] is a principal ideal domain and ℤ[x] a unique factorisation domain, and in both the primes are exactly the
 * irreducibles. Irreducibility depends on the coefficient ring: x² - 2 is irreducible over ℚ but not over ℝ, x² + 1
 * over ℝ but not over ℂ, and 2x + 2 over ℚ but not over ℤ, where 2 is not a unit. Coprimality does not: gcd is
 * computed by Euclid's algorithm inside the smallest field holding the coefficients, and stays the same in any larger one.
 */
namespace cppmath {
namespace algebra {

/** @brief The coefficient rings that `is_irreducible` and `is_prime` ask about. */
enum class Over {
    Integers,   ///< ℤ[x]: the units are ±1, so a common integer factor makes a polynomial reducible
    Rationals,  ///< ℚ[x]: factoring over ℚ decides it (`is_irreducible_rational`)
    Reals,      ///< ℝ[x]: irreducible means degree 1, or degree 2 with a negative discriminant
    Complex     ///< ℂ[x]: irreducible means degree 1, by the fundamental theorem of algebra
};

/**
 * @brief Whether p is irreducible in R[x], for R = ℤ, ℚ, ℝ or ℂ, exactly.
 *
 * Over ℤ a constant is irreducible when it is ± a prime, and a non-constant p when it is primitive (its coefficients
 * have no common factor) and irreducible over ℚ (Gauss's lemma). Over ℝ every polynomial of degree 3 or more
 * factors, since its non-real roots come in conjugate pairs; over ℂ, every polynomial of degree 2 or more.
 * @throws std::invalid_argument if p is zero, or if R = ℤ and a coefficient is not an integer.
 */
bool is_irreducible(const RationalPolynomial& p, Over ring);

/**
 * @brief Whether p is prime in R[x]. In these rings (unique factorisation domains) that is the same as irreducible.
 * @throws std::invalid_argument as for is_irreducible.
 */
bool is_prime(const RationalPolynomial& p, Over ring);

/** @brief Bézout's identity s a + t b = g, with g = gcd(a, b) monic (zero only when a = b = 0). */
template <class T, class Ring = NumberRing<T>>
struct Bezout {
    Polynomial<T, Ring> g;  ///< the monic gcd
    Polynomial<T, Ring> s;  ///< the coefficient of a
    Polynomial<T, Ring> t;  ///< the coefficient of b
};

/**
 * @brief The extended Euclidean algorithm: gcd(a, b) and polynomials s, t with s a + t b = gcd(a, b).
 *
 * Over a field, deg s < deg b and deg t < deg a (unless a or b is constant). Needs exact field coefficients
 * (`BigRational`, `core::Rational`, F_p).
 * @throws std::invalid_argument if the rings differ.
 */
template <class T, class Ring>
Bezout<T, Ring> extended_gcd(const Polynomial<T, Ring>& a, const Polynomial<T, Ring>& b) {
    using P = Polynomial<T, Ring>;
    if (!(a.ring() == b.ring())) throw std::invalid_argument("extended_gcd: the polynomials are over different rings");
    const Ring& R = a.ring();
    // Invariant: s0 a + t0 b = r0 and s1 a + t1 b = r1; each step replaces (r0, r1) by (r1, r0 mod r1).
    P r0 = a, r1 = b, s0 = P::constant(R.one(), R), s1 = P::zero(R), t0 = P::zero(R), t1 = P::constant(R.one(), R);
    while (!r1.is_zero()) {
        auto qr = r0.divmod(r1);
        P r2 = std::move(qr.second), s2 = s0 - qr.first * s1, t2 = t0 - qr.first * t1;
        r0 = std::move(r1);
        r1 = std::move(r2);
        s0 = std::move(s1);
        s1 = std::move(s2);
        t0 = std::move(t1);
        t1 = std::move(t2);
    }
    if (r0.is_zero()) return {r0, s0, t0};
    const P scale = P::constant(R.div(R.one(), r0.coefficients().back()), R);   // make the gcd monic
    return {r0 * scale, s0 * scale, t0 * scale};
}

/**
 * @brief Whether a and b are coprime: their gcd is a nonzero constant. Two zero polynomials are not.
 *
 * The same over every field that contains the coefficients, so there is no `Over` argument.
 * @throws std::invalid_argument if the rings differ.
 */
template <class T, class Ring>
bool coprime(const Polynomial<T, Ring>& a, const Polynomial<T, Ring>& b) {
    const Polynomial<T, Ring> g = gcd(a, b);
    return !g.is_zero() && g.degree() == 0;
}

/** @brief A real polynomial as leading · ∏ f_k^{m_k}, with each f_k monic and irreducible over ℝ. */
struct RealFactorization {
    double leading = 0;                                             ///< the leading coefficient
    std::vector<std::pair<Polynomial<double>, unsigned>> factors;  ///< (x - r) and x² + bx + c with b² < 4c, and multiplicities
};

/**
 * @brief Factor p over ℝ into linear factors and irreducible quadratics, numerically.
 *
 * From `complex_roots`: a real root r gives x - r, and a conjugate pair a ± bi gives x² - 2a x + (a² + b²).
 * Linear factors come first, by root; then the quadratics.
 * @throws std::invalid_argument if p is zero, or as for complex_roots.
 */
RealFactorization factor_over_reals(const Polynomial<double>& p, double tolerance = 1e-12);

} // namespace algebra
} // namespace cppmath
