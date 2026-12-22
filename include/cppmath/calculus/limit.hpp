#pragma once
#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/Steps.hpp"
#include <string>

/**
 * @brief Limits of real functions of one variable: lim_{x → a} f(x), one- or two-sided, at finite points or ±∞.
 *
 * `limit` works symbolically and checks itself numerically:
 *  1. **Limit laws** over the extended reals: the limit of a sum, product, quotient or power is computed from the
 *     limits of its parts, and continuous functions pass the limit through (exp(−∞) = 0, atan(∞) = π/2,
 *     log(0⁺) = −∞, c/0⁺ = ±∞ by the sign of the denominator nearby).
 *  2. **Indeterminate forms** are rewritten until L'Hôpital's rule applies: 0/0 and ∞/∞ by differentiating numerator
 *     and denominator; 0·∞ as ∞ / (1/0); ∞ − ∞ as (1/b − 1/a) / (1/(ab)); 1^∞, 0⁰ and ∞⁰ through exp(v · log u).
 *     First, 1^∞ is tried as the standard limit (1 + a/t)^t → e^a: u^v → e^L when L = lim (u − 1)·v follows from
 *     the limit laws alone.
 *  3. **At ±∞** the variable is replaced by ±1/x and the limit taken at 0⁺.
 *  4. **Numerically:** f is sampled at a + h for a sequence h → 0 and the values are extrapolated to h = 0
 *     (Richardson), or seen to grow without bound. Every symbolic answer is compared with this estimate when it is
 *     reliable; when the symbolic route fails (sin(1/x) · x², piecewise functions), the numerical value is the answer.
 *
 * @code
 *   limit(*parse("sin(x)/x"), "x", *parse("0"));            // 1, by L'Hôpital's rule
 *   limit(*parse("(1 + 1/x)^x"), "x", *parse("inf"));       // e
 *   limit(*parse("1/x"), "x", *parse("0"), Side::Right);    // inf
 * @endcode
 */
namespace cppmath {
namespace calculus {

/** @brief The direction of approach. */
enum class Side {
    Both,   ///< the two-sided limit: both one-sided limits must exist and agree (at an end of the domain, the one inside)
    Left,   ///< x → a⁻ (from below)
    Right   ///< x → a⁺ (from above)
};

/** @brief A limit and how it was found. */
struct LimitResult {
    core::ExprPtr value;   ///< the limit: an exact expression, `inf` or `-inf`; or a number if only found numerically
    double numeric = 0;    ///< its value as a double (±infinity for an infinite limit)
    bool exact = false;    ///< whether `value` is exact (false: a numerical estimate)
    std::string method;    ///< e.g. "substitution", "L'Hôpital's rule (2 times)", "numerical extrapolation"
};

/**
 * @brief lim f(x) as `var` → `point` from `side`. The point may be any closed expression, `inf` or `-inf` (at ±∞
 *        the side is implied, and `side` is ignored).
 * @param steps if not null: each rewrite of an indeterminate form, each use of the standard limit for e^a, and each application of L'Hôpital's rule (with the
 *        quotient it leads to), the final evaluation, or the numerical estimate. A two-sided limit shows the steps from
 *        the right, then that both sides agree.
 * @throws std::invalid_argument if f has a free variable other than `var`, or the point is not a closed expression;
 *         std::domain_error if the limit does not exist (the one-sided limits differ, f oscillates, or f isn't
 *         defined beside the point) or could not be determined.
 */
LimitResult limit(const core::Expression& f, const std::string& var, const core::Expression& point,
                  Side side = Side::Both, core::StepLog* steps = nullptr);

/**
 * @brief The limit by numerical extrapolation alone, as a double (±infinity for divergence to ±∞).
 * @param point finite, or ±infinity.
 * @throws std::invalid_argument as `limit`; std::domain_error if the values don't settle to a limit (to a relative
 *         1e-7), or the one-sided limits differ.
 */
double numeric_limit(const core::Expression& f, const std::string& var, double point, Side side = Side::Both);

} // namespace calculus
} // namespace cppmath
