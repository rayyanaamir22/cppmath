#pragma once
#include "cppmath/diffeq/problem.hpp"
#include <limits>
#include <string>

/**
 * @brief Existence and uniqueness of solutions to initial value problems (Picard–Lindelöf, Peano).
 *
 * **Picard–Lindelöf.** For y′ = f(x, y), y(x₀) = y₀, suppose f is continuous on R = [x₀ − a, x₀ + a] × [y₀ − b, y₀ + b]
 * and Lipschitz in y there: |f(x, y₁) − f(x, y₂)| ≤ L |y₁ − y₂| (a bounded ∂f/∂y is enough). With M = max |f| on R,
 * there is exactly one solution on |x − x₀| ≤ h = min(a, b / M). It is the limit of Picard's iterates
 * y_{k+1}(x) = y₀ + ∫_{x₀}^x f(t, y_k(t)) dt, which contract.
 *
 * **Peano.** Continuity of f alone still gives a solution on |x − x₀| ≤ h, but not uniqueness: y′ = √|y|, y(0) = 0 is
 * solved by y = 0 and by y = x²/4 (for x ≥ 0).
 *
 * **Linear equations** y′ = p(x) y + q(x) do better: the solution exists, and is unique, on the whole open interval
 * around x₀ where p and q are continuous.
 */
namespace cppmath {
namespace diffeq {

/** @brief What the existence theorems say about an initial value problem. */
enum class Verdict {
    Unique,      ///< Picard–Lindelöf applies: exactly one solution near x₀
    Exists,      ///< only Peano applies (f is continuous, not Lipschitz in y): a solution exists, maybe several
    Unknown      ///< neither applies (f is not continuous at the initial point), so nothing follows
};

/** @brief The verdict for y′ = f(x, y), y(x₀) = y₀, with the quantities the theorems use. */
struct ExistenceReport {
    Verdict verdict = Verdict::Unknown;  ///< which theorem applies
    double x0 = 0;                       ///< the initial point
    double y0 = 0;                       ///< the initial value
    double a = 0;                        ///< the rectangle's half-width in x (0 if no rectangle works)
    double b = 0;                        ///< its half-height in y
    double bound = 0;                    ///< M ≥ max |f| on the rectangle (sampled)
    double lipschitz = std::numeric_limits<double>::quiet_NaN();  ///< L ≥ max |∂f/∂y| there, NaN if unbounded
    double h = 0;                        ///< a solution exists on |x − x₀| ≤ h = min(a, b/M)
    bool linear = false;                 ///< whether the equation is linear in y
    double from = 0;                     ///< for a linear equation: the solution is unique on (from, to)
    double to = 0;                       ///< (±∞ if p and q are continuous beyond the search window of ±100)
    std::string reason;                  ///< the argument, in a sentence
};

/**
 * @brief Checks the hypotheses of Picard–Lindelöf and Peano for a first-order initial value problem.
 *
 * f = y′ comes from `Ode::highest_derivative`. The rectangle is tried with a = b = 1, then smaller (down to 0.01), until f
 * is continuous on it. Continuity and the bounds M and L are checked numerically: on a 21 x 21 grid of R, and along
 * the lines x = x₀ and y = y₀ by `calculus::discontinuities`. So a singularity between the samples can be missed.
 * @throws std::invalid_argument unless the problem is first order with one condition y(x₀) = y₀ at numbers, and is
 *         solved for y′.
 */
ExistenceReport existence_uniqueness(const Problem& problem);

} // namespace diffeq
} // namespace cppmath
