#pragma once
#include "cppmath/core/Expression.hpp"
#include <string>
#include <vector>

/**
 * @brief Where an expression stops being continuous: the hypothesis that the fundamental theorem of calculus and
 *        Picard–Lindelöf's theorem need.
 */
namespace cppmath {
namespace calculus {

/** @brief A point, or an interval, of [a, b] where f is not continuous (or not defined), with why. */
struct Discontinuity {
    double from;         ///< where it starts
    double to;           ///< where it ends; equal to `from` for a single point
    std::string reason;  ///< e.g. "a denominator is 0", "the logarithm of a non-positive number"
    /// Whether it is a single point.
    bool is_point() const { return from == to; }
};

/**
 * @brief The points and intervals of [a, b] where f, a function of `var`, is not continuous, sorted.
 *
 * The elementary functions are continuous wherever they are defined, so this collects the conditions for f to be
 * defined, from its tree, and finds where each fails:
 * - a denominator v of u / v, or the base of a negative integer power, must not be 0;
 * - the argument of `log`, and the base of a power whose exponent depends on `var` or is negative and not an integer,
 *   must be positive; that of `sqrt` and a fractional power, non-negative;
 * - the argument of `asin` and `acos` must lie in [-1, 1]; `tan` is undefined where cos is 0;
 * - `if(c, p, q)` can jump where its condition switches, so the points where p ≠ q there are included.
 *
 * Zeros are found by sampling 2000 points and refining by Brent's method, and zeros where a function only touches 0
 * (x² at 0) by minimising |g| near the samples where it is smallest. So it is numerical: a zero between two samples,
 * without a sign change, that no sample comes near can be missed.
 * @throws std::invalid_argument if a > b, or f has a free variable other than `var`.
 */
std::vector<Discontinuity> discontinuities(const core::Expression& f, const std::string& var, double a, double b);

/** @brief Whether f is continuous on all of [a, b]: `discontinuities` finds nothing. @throws as `discontinuities`. */
bool continuous_on(const core::Expression& f, const std::string& var, double a, double b);

} // namespace calculus
} // namespace cppmath
