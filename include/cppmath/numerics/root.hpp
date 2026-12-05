#pragma once
#include <cmath>
#include <functional>
#include <utility>
#include <vector>

/**
 * @brief Numerical methods (solvers, interpolation, etc.)
 */
namespace cppmath {
namespace numerics {

/// A real function of one real variable.
using RealFunction = std::function<double(double)>;

/**
 * @brief Computes the square root using Newton's method.
 * @param x The number to find the square root of.
 * @param tolerance The tolerance for convergence (default: 1e-10).
 * @param max_iterations Maximum number of iterations (default: 100).
 * @return The square root of x.
 */
double newton_sqrt(double x, double tolerance = 1e-10, int max_iterations = 100);

/**
 * @brief Computes the cube root using Newton's method.
 * @param x The number to find the cube root of.
 * @param tolerance The tolerance for convergence (default: 1e-10).
 * @param max_iterations Maximum number of iterations (default: 100).
 * @return The cube root of x.
 */
double newton_cbrt(double x, double tolerance = 1e-10, int max_iterations = 100);

/**
 * @brief A root of f in [a, b] by bisection: halve the interval, keeping the half where f changes sign.
 *
 * Slow (one bit per step) but certain: it needs only that f is continuous and f(a), f(b) differ in sign.
 * @return x with |interval| <= tolerance (1 + |x|), or an exact zero.
 * @throws std::invalid_argument if f(a) and f(b) have the same sign (no bracket), or a or b is not finite.
 */
double bisect(const RealFunction& f, double a, double b, double tolerance = 1e-12);

/**
 * @brief A root of f in [a, b] by Brent's method: inverse quadratic interpolation and secant steps, with bisection as
 *        a safeguard whenever they don't make enough progress.
 *
 * As certain as bisection, and usually as fast as the secant method. The default choice for a bracketed root.
 * @throws std::invalid_argument if f(a) and f(b) have the same sign, or after `max_iterations` without converging.
 */
double brent(const RealFunction& f, double a, double b, double tolerance = 1e-12, int max_iterations = 200);

/**
 * @brief A root of f by Newton's method from x0: x <- x - f(x) / f'(x).
 *
 * Converges quadratically near a simple root, linearly near a multiple one, and may not converge at all from a poor
 * start.
 * @throws std::invalid_argument if f'(x) is 0 or a step leaves the finite numbers, or after `max_iterations` steps.
 */
double newton(const RealFunction& f, const RealFunction& derivative, double x0, double tolerance = 1e-12,
              int max_iterations = 100);

/**
 * @brief The subintervals of [a, b] where f changes sign (or is exactly 0 at an end), found by sampling f at `samples`
 *        equally spaced points.
 *
 * Each interval holds at least one root. Roots closer together than the spacing, and roots where f touches 0 without
 * changing sign, can be missed. Points where f is undefined (it throws or returns NaN) are skipped.
 * @throws std::invalid_argument if a >= b, a or b is not finite, or samples < 2.
 */
std::vector<std::pair<double, double>> sign_changes(const RealFunction& f, double a, double b, int samples = 1000);
}
}
