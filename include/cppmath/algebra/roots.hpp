#pragma once
#include "cppmath/algebra/polynomial.hpp"
#include "cppmath/core/Rational.hpp"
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

/**
 * @brief The square-free factorisation: monic, pairwise coprime factors f_m without repeated roots, such that
 *        p = leading(p) * f_1 * f_2^2 * f_3^3 * ...
 *
 * The roots of f_m are exactly the roots of p of multiplicity m. Found without knowing any root, from
 * gcd(p, p'), which keeps every root with its multiplicity lowered by one.
 *
 * Needs an exact field (`core::Rational`, F_p, ...); it does not compile for floating-point or integer types.
 * @return the pairs (f_m, m) with f_m not constant, by ascending m; none for a constant.
 * @throws std::invalid_argument if p is zero, or the field's characteristic is at most the degree of p, where p'
 *         no longer sees every repeated root (x^p has derivative 0 in F_p).
 * @throws std::out_of_range from `core::Rational`, if the numbers outgrow it.
 */
template <class T, class Ring>
std::vector<std::pair<Polynomial<T, Ring>, unsigned>> square_free_factors(const Polynomial<T, Ring>& p) {
    static_assert(!std::is_arithmetic<T>::value, "square_free_factors needs an exact field, such as core::Rational");
    if (p.is_zero()) throw std::invalid_argument("square_free_factors: the zero polynomial has no factorisation");
    for (int n = 1; n <= p.degree(); ++n)
        if (p.ring().is_zero(p.ring().integer(n)))
            throw std::invalid_argument("square_free_factors: the characteristic must be 0 or exceed the degree");

    std::vector<std::pair<Polynomial<T, Ring>, unsigned>> factors;
    Polynomial<T, Ring> rest = gcd(p, p.derivative());         // f_2 f_3^2 f_4^3 ...
    Polynomial<T, Ring> distinct = p.monic() / rest;           // f_1 f_2 f_3 ...
    for (unsigned m = 1; distinct.degree() > 0; ++m) {
        Polynomial<T, Ring> higher = gcd(distinct, rest);      // the roots of multiplicity above m
        Polynomial<T, Ring> exactly = distinct / higher;
        if (exactly.degree() > 0) factors.emplace_back(std::move(exactly), m);
        rest = rest / higher;
        distinct = std::move(higher);
    }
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
