#pragma once
#include "cppmath/algebra/polynomial.hpp"
#include <stdexcept>

/**
 * @file resultant.hpp
 * @brief Resultants and discriminants of polynomials over a field, exactly.
 */

namespace cppmath {
namespace algebra {

namespace detail {
template <class T, class Ring>
T power(const Ring& ring, const T& base, std::ptrdiff_t e) {
    T out = ring.one();
    for (std::ptrdiff_t k = 0; k < e; ++k) out = ring.mul(out, base);
    return out;
}
} // namespace detail

/**
 * @brief The resultant res(a, b) = lc(a)^(deg b) ∏ b(α) over the roots α of a.
 *
 * It is zero exactly when a and b have a common root, and it is a polynomial in their coefficients. It is computed by
 * the Euclidean algorithm and not from the Sylvester determinant: with r = a mod b,
 * res(a, b) = (−1)^(deg a · deg b) lc(b)^(deg a − deg r) res(b, r), until one side is a constant c, where
 * res(c, b) = c^(deg b). The coefficients must lie in a field, such as ℚ (`BigRational`) or F_p.
 * @return zero if either polynomial is zero; 1 if both are nonzero constants.
 */
template <class T, class Ring>
T resultant(const Polynomial<T, Ring>& a, const Polynomial<T, Ring>& b) {
    const Ring& ring = a.ring();
    if (a.is_zero() || b.is_zero()) return ring.zero();
    T scale = ring.one();
    Polynomial<T, Ring> p = a, q = b;
    for (;;) {
        const std::ptrdiff_t dp = p.degree(), dq = q.degree();
        if (dq == 0) return ring.mul(scale, detail::power(ring, q.leading(), dp));
        if (dp == 0) return ring.mul(scale, detail::power(ring, p.leading(), dq));
        Polynomial<T, Ring> r = p % q;
        if (r.is_zero()) return ring.zero();   // q divides p: a common root
        if ((dp * dq) % 2 != 0) scale = ring.neg(scale);
        scale = ring.mul(scale, detail::power(ring, q.leading(), dp - r.degree()));
        p = std::move(q);
        q = std::move(r);
    }
}

/**
 * @brief The discriminant lc(f)^(2n−2) ∏_{i<j} (α_i − α_j)² of a polynomial f of degree n ≥ 1 over a field.
 *
 * Zero exactly when f has a repeated root. Over ℚ, whether it is a square says whether the Galois group of f lies in the
 * alternating group, since √disc = ∏_{i<j} (α_i − α_j) changes sign under every odd permutation of the roots.
 * Computed as (−1)^(n(n−1)/2) lc(f)^(n−2−deg f′) res(f, f′), which is the usual res(f, f′)/lc(f) when deg f′ = n − 1
 * (in characteristic p, f′ can drop further). A linear polynomial has discriminant 1; x² + bx + c has b² − 4c.
 * @throws std::invalid_argument if f has degree less than 1.
 */
template <class T, class Ring>
T discriminant(const Polynomial<T, Ring>& f) {
    const Ring& ring = f.ring();
    const std::ptrdiff_t n = f.degree();
    if (n < 1) throw std::invalid_argument("discriminant: the polynomial must have degree at least 1");
    const Polynomial<T, Ring> d = f.derivative();
    if (d.is_zero()) return ring.zero();   // f = g(x^p): every root is repeated
    T out = resultant(f, d);
    if ((n * (n - 1) / 2) % 2 != 0) out = ring.neg(out);
    const std::ptrdiff_t k = n - 2 - d.degree();   // at least −1
    if (k < 0) return ring.div(out, f.leading());
    return ring.mul(out, detail::power(ring, f.leading(), k));
}

} // namespace algebra
} // namespace cppmath
