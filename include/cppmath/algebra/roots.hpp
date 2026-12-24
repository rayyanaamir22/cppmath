#pragma once
#include "cppmath/algebra/polynomial.hpp"
#include "cppmath/core/Rational.hpp"
#include <algorithm>
#include <complex>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

/**
 * @brief Roots of polynomials with their multiplicities, real and complex.
 */
namespace cppmath {
namespace algebra {

namespace detail {
// Whether a coefficient ring can tell its characteristic p and take p-th roots of its elements (see NumberRing).
template <class Ring, class T, class = void>
struct has_pth_roots : std::false_type {};
template <class Ring, class T>
struct has_pth_roots<Ring, T, std::void_t<decltype(std::declval<const Ring&>().characteristic()),
                                          decltype(std::declval<const Ring&>().pth_root(std::declval<const T&>()))>>
    : std::true_type {};

// The polynomial whose p-th power is f, given that f' = 0, so that only powers x^(kp) occur. In characteristic p,
// (a + b)^p = a^p + b^p, so the p-th power of the sum of c_k x^k is the sum of c_k^p x^(kp).
template <class T, class Ring>
Polynomial<T, Ring> pth_root(const Polynomial<T, Ring>& f, unsigned p) {
    std::vector<T> c;
    for (std::size_t k = 0; k * p < f.coefficients().size(); ++k) c.push_back(f.ring().pth_root(f.coefficients()[k * p]));
    return Polynomial<T, Ring>(std::move(c), f.ring());
}

template <class T, class Ring>
void square_free(const Polynomial<T, Ring>& f, unsigned scale, std::vector<std::pair<Polynomial<T, Ring>, unsigned>>& out) {
    // Factors whose multiplicity m the characteristic doesn't divide: (x - a)^m has derivative m (x - a)^(m-1),
    // so gcd(f, f') keeps each with multiplicity one less, and comparing the two sorts them by multiplicity.
    Polynomial<T, Ring> rest = gcd(f, f.derivative());   // f itself if f' = 0
    Polynomial<T, Ring> distinct = f.monic() / rest;     // each of those factors once
    for (unsigned m = 1; distinct.degree() > 0; ++m) {
        Polynomial<T, Ring> higher = gcd(distinct, rest);   // those of multiplicity above m
        Polynomial<T, Ring> exactly = distinct / higher;
        if (exactly.degree() > 0) out.emplace_back(std::move(exactly), m * scale);
        rest = rest / higher;
        distinct = std::move(higher);
    }
    // What is left has only factors whose multiplicity the characteristic p divides: (x - a)^p has derivative 0, so
    // the derivative couldn't see them. It is a p-th power; factor its p-th root and multiply the multiplicities by p.
    if (rest.degree() > 0) {
        if constexpr (has_pth_roots<Ring, T>::value) {
            const auto p = static_cast<unsigned>(f.ring().characteristic());
            square_free(pth_root(rest, p), scale * p, out);
        } else {
            throw std::invalid_argument("square_free_factors: a factor's multiplicity is a multiple of the characteristic, "
                                        "and the coefficient ring has no characteristic() and pth_root()");
        }
    }
}
} // namespace detail

/**
 * @brief The square-free factorisation: monic, pairwise coprime factors f_m without repeated roots, such that
 *        p = leading(p) * f_1 * f_2^2 * f_3^3 * ...
 *
 * The roots of f_m (in any extension field) are exactly the roots of p of multiplicity m. Found without knowing any
 * root, from gcd(p, p'), which keeps every root with its multiplicity lowered by one.
 *
 * In characteristic p that misses factors repeated a multiple of p times: (x - a)^p has derivative 0. What is left
 * over is then a p-th power, so the algorithm takes its p-th root and starts again. That needs the coefficient ring
 * to provide `characteristic()` and `pth_root(a)`, as `abstract_algebra::example::FiniteFieldCoefficients` does.
 *
 * Needs an exact field (`core::Rational`, F_p, ...); it does not compile for floating-point or integer types.
 * @return the pairs (f_m, m) with f_m not constant, by ascending m; none for a constant.
 * @throws std::invalid_argument if p is zero, or if a factor's multiplicity is a multiple of the characteristic and
 *         the ring can't take p-th roots.
 * @throws std::out_of_range from `core::Rational`, if the numbers outgrow it.
 */
template <class T, class Ring>
std::vector<std::pair<Polynomial<T, Ring>, unsigned>> square_free_factors(const Polynomial<T, Ring>& p) {
    static_assert(!std::is_arithmetic<T>::value, "square_free_factors needs an exact field, such as core::Rational");
    if (p.is_zero()) throw std::invalid_argument("square_free_factors: the zero polynomial has no factorisation");
    std::vector<std::pair<Polynomial<T, Ring>, unsigned>> factors;
    detail::square_free(p, 1, factors);
    // Each round finds multiplicities the characteristic doesn't divide, and the next round multiplies by p, so no
    // multiplicity is found twice. Sorting is all that's left.
    std::sort(factors.begin(), factors.end(), [](const auto& a, const auto& b) { return a.second < b.second; });
    return factors;
}

/** @brief A real root. */
struct RealRoot {
    double value;           ///< where
    unsigned multiplicity;  ///< how often it is repeated, at least 1
};

/** @brief A complex root (real ones have imaginary part exactly 0). */
struct ComplexRoot {
    std::complex<double> value;  ///< where
    unsigned multiplicity;       ///< how often it is repeated, at least 1
};

/**
 * @brief All complex roots of p; their multiplicities add up to the degree.
 *
 * Aberth's method finds every root at once. A root of multiplicity m comes out of it as m scattered approximations,
 * because rounding moves such a root by about 1e-16 to the power 1/m. They are merged when the merged roots reproduce
 * p's coefficients to within `tolerance`, so a reported repetition is always consistent with p. Roots are
 * merged closest first, all over the plane at once, so a repeated root may stay split if some other, distinct roots are
 * closer together than its approximations.
 *
 * Non-real roots come in exact conjugate pairs. Sorted by real part, then imaginary part.
 * @param p         the polynomial.
 * @param tolerance error allowed in each coefficient, relative to its size. Two distinct roots closer than about
 *                  twice its square root (by default 2e-6 of their size) are therefore reported as one.
 * @throws std::invalid_argument if p is zero or has a non-finite coefficient, if `tolerance` is negative or NaN, if
 *         the iteration doesn't converge, or if the coefficients or roots span too wide a range for a double.
 */
std::vector<ComplexRoot> complex_roots(const Polynomial<double>& p, double tolerance = 1e-12);

/**
 * @brief All complex roots of a polynomial with complex coefficients; their multiplicities add up to the degree.
 *
 * The same method and tolerance as for real coefficients, without the conjugate pairs: those come from real
 * coefficients only. Sorted by real part, then imaginary part.
 * @throws std::invalid_argument as for the real version.
 */
std::vector<ComplexRoot> complex_roots(const Polynomial<std::complex<double>>& p, double tolerance = 1e-12);

/**
 * @brief A polynomial written as a_n (z - r_1)^{m_1} ... (z - r_k)^{m_k} over the complex numbers.
 *
 * What the Fundamental Theorem of Algebra promises: ℂ is algebraically closed, so every non-constant polynomial with
 * complex coefficients has a root, and dividing it out again and again splits the polynomial into linear factors.
 * Invariant: the multiplicities add up to the degree (the n-roots corollary), and the roots are distinct.
 */
struct ComplexFactorization {
    std::complex<double> leading;    ///< a_n, the leading coefficient
    std::vector<ComplexRoot> roots;  ///< the distinct roots r_i with their multiplicities m_i, as from `complex_roots`
    /** @brief The degree n: the number of roots counted with multiplicity. */
    std::size_t degree() const;
    /** @brief The product a_n (z - r_1)^{m_1} ... at z, which equals p(z) up to rounding. */
    std::complex<double> operator()(std::complex<double> z) const;
};

/**
 * @brief Factor p over ℂ into linear factors (the Fundamental Theorem of Algebra), numerically.
 *
 * The roots come from `complex_roots(p, tolerance)`; a constant has none. The count is checked: n roots for degree n,
 * counted with multiplicity.
 * @throws std::invalid_argument if p is zero, or as for complex_roots.
 */
ComplexFactorization factor_over_complex(const Polynomial<double>& p, double tolerance = 1e-12);

/** @brief The same for complex coefficients. @throws std::invalid_argument if p is zero, or as for complex_roots. */
ComplexFactorization factor_over_complex(const Polynomial<std::complex<double>>& p, double tolerance = 1e-12);

/**
 * @brief The real roots of p with multiplicities, ascending: the real ones among `complex_roots(p, tolerance)`.
 *
 * For the roots alone, `real_roots` is simpler and treats each one by bisection.
 * @throws std::invalid_argument as for complex_roots.
 */
std::vector<RealRoot> real_roots_with_multiplicity(const Polynomial<double>& p, double tolerance = 1e-12);

/**
 * @brief The real roots of p, ascending, with exact multiplicities (from `square_free_factors`).
 *
 * No tolerance is involved: a root is repeated exactly when p says so. The positions come from `real_roots` on each factor,
 * so two distinct roots of the same multiplicity that are too close for a double may be found as one.
 * @throws std::invalid_argument if p is zero.
 * @throws std::out_of_range if the exact computation outgrows `core::Rational`, which happens at moderate degrees.
 */
std::vector<RealRoot> real_roots_with_multiplicity(const Polynomial<core::Rational>& p);

} // namespace algebra
} // namespace cppmath
