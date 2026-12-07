#pragma once
#include "cppmath/numerics/root.hpp"
#include <cstddef>
#include <vector>

/**
 * @brief Numerical integration: ∫ₐᵇ f(x) dx by quadrature rules, from the textbook rules to adaptive ones with error
 *        estimates.
 *
 * | rule | error for smooth f, n points | use |
 * |---|---|---|
 * | `trapezoid` | O(h²) (exponentially small for periodic f over a period) | teaching; periodic integrands |
 * | `simpson` | O(h⁴) | teaching; tabulated data |
 * | `gauss_legendre` | exact for polynomials of degree 2n − 1 | smooth f, fixed cost |
 * | `adaptive_simpson` | to a tolerance | simple adaptive rule |
 * | `gauss_kronrod`, `integrate` | to a tolerance | the default: adaptive, robust, infinite bounds |
 *
 * The fixed rules return a number. The adaptive ones return a `QuadratureResult` with an error estimate and the
 * number of evaluations, and throw when they can't meet the tolerance.
 */
namespace cppmath {
namespace numerics {

/** @brief An integral, an estimate of its error, and the work it took. */
struct QuadratureResult {
    double value = 0;              ///< the integral
    double error = 0;              ///< an estimate of |value − exact|
    std::size_t evaluations = 0;   ///< how many times f was evaluated
};

/**
 * @brief The composite trapezoid rule with n panels: h (f₀/2 + f₁ + ... + fₙ₋₁ + fₙ/2), h = (b − a)/n.
 * @throws std::invalid_argument if n < 1 or a bound is not finite.
 */
double trapezoid(const RealFunction& f, double a, double b, std::size_t n);

/**
 * @brief The composite Simpson rule with n panels (n even): (h/3)(f₀ + 4f₁ + 2f₂ + 4f₃ + ... + fₙ), exact for cubics.
 * @throws std::invalid_argument if n is odd or 0, or a bound is not finite.
 */
double simpson(const RealFunction& f, double a, double b, std::size_t n);

/** @brief The nodes and weights of a quadrature rule on [−1, 1]: ∫ f ≈ Σ wᵢ f(xᵢ). */
struct QuadratureRule {
    std::vector<double> nodes;     ///< ascending, in (−1, 1)
    std::vector<double> weights;   ///< positive, summing to 2
};

/**
 * @brief The n-point Gauss–Legendre rule: the nodes are the roots of the Legendre polynomial Pₙ, which makes the rule
 *        exact for every polynomial of degree up to 2n − 1, the most any n-point rule can achieve.
 *
 * The roots are found by Newton's method from Tricomi's estimates, with Pₙ and Pₙ′ from the three-term recurrence.
 * @throws std::invalid_argument if n is 0 or above 500.
 */
QuadratureRule gauss_legendre_rule(std::size_t n);

/**
 * @brief ∫ₐᵇ f by the n-point Gauss–Legendre rule, mapped from [−1, 1] to [a, b].
 * @throws std::invalid_argument as `gauss_legendre_rule`, or if a bound is not finite.
 */
double gauss_legendre(const RealFunction& f, double a, double b, std::size_t n);

/**
 * @brief Adaptive Simpson: Simpson's rule on [a, b] and on its two halves; if they differ by more than 15 · tolerance
 *        the halves are refined recursively, each with half the tolerance. The difference / 15 is Richardson's
 *        estimate of the halves' error, and is added back as a correction.
 * @throws std::invalid_argument if a bound is not finite, f is not finite somewhere it is sampled, or the recursion
 *         passes `max_depth` before meeting the tolerance.
 */
QuadratureResult adaptive_simpson(const RealFunction& f, double a, double b, double tolerance = 1e-10,
                                  int max_depth = 50);

/**
 * @brief Adaptive Gauss–Kronrod (G7–K15): each panel gets the 15-point Kronrod value, and its difference from the
 *        embedded 7-point Gauss value as the error estimate; the panel with the largest error is split in two until
 *        the total error is at most tolerance · max(1, |value|).
 *
 * The 15 points include the 7 Gauss points, so the error estimate costs no extra evaluations. No node lies on a panel's
 * end, so integrable singularities at a or b (1/√x on [0, 1]) are fine.
 * @throws std::invalid_argument if a bound is not finite, the integrand is not finite at a node, or `max_panels` panels
 *         don't reach the tolerance.
 */
QuadratureResult gauss_kronrod(const RealFunction& f, double a, double b, double tolerance = 1e-10,
                               std::size_t max_panels = 2000);

/**
 * @brief ∫ₐᵇ f, with a or b allowed to be ±infinity: the default integrator.
 *
 * Finite bounds go straight to `gauss_kronrod`. Infinite ones are mapped to a finite interval first:
 * [a, ∞) by x = a + t/(1 − t), t ∈ [0, 1), and (−∞, ∞) by x = t/(1 − t²), t ∈ (−1, 1), with the Jacobian folded into
 * the integrand. Reversed bounds give the negated integral.
 * @throws std::invalid_argument as `gauss_kronrod` (a divergent integral, such as ∫₁^∞ dx/x, fails to converge).
 */
QuadratureResult integrate(const RealFunction& f, double a, double b, double tolerance = 1e-10);

/**
 * @brief ∫∫ f(x, y) over the rectangle [ax, bx] × [ay, by], as iterated integrals: the inner integral over y is itself
 *        computed by `integrate` at each x node of the outer one. Bounds may be infinite.
 * @throws std::invalid_argument as `integrate`, for either integral.
 */
QuadratureResult integrate2d(const std::function<double(double, double)>& f, double ax, double bx, double ay, double by,
                             double tolerance = 1e-9);

} // namespace numerics
} // namespace cppmath
