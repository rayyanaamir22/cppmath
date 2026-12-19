#pragma once
#include "cppmath/core/Steps.hpp"
#include "cppmath/diffeq/problem.hpp"
#include "cppmath/diffeq/solution.hpp"
#include <limits>
#include <string>

namespace cppmath {
namespace diffeq {

/** @brief Choices for `solve_ode`. */
struct OdeOptions {
    /// For a numerical answer: integrate from the conditions' point to here (NaN: 10 past it).
    double numeric_end = std::numeric_limits<double>::quiet_NaN();
    numerics::AdaptiveOptions tolerances;  ///< for a numerical answer
    bool allow_numeric = true;             ///< if false, an equation no exact method solves throws instead
    ProblemOptions reading;                ///< how `solve_ode(text)` reads the problem
    core::StepLog* steps = nullptr;        ///< if not null, the method's steps are recorded here
};

/**
 * @brief Solves an ordinary differential equation, exactly where a classical method applies.
 *
 * Methods, in order (the first that applies is used):
 *  1. **First order, linear:** y' + p(x) y = q(x), by the integrating factor e^{∫p}.
 *  2. **First order, separable:** y' = A(x) B(y), from ∫ dy / B = ∫ A dx. The answer is explicit when the solver
 *     can isolate y, otherwise implicit. Constant solutions (B(y) = 0) are mentioned in `notes`.
 *  3. **First order, exact:** M + N y' = 0 with ∂M/∂y = ∂N/∂x, whose solutions are the level sets of a potential.
 *  4. **Linear with constant coefficients,** any order: e^{rx}, x^k e^{rx} and e^{ax} cos/sin(bx) from the roots of
 *     the characteristic polynomial (exact over ℚ, with radicals for quadratic factors), plus a particular solution
 *     by undetermined coefficients for a right side made of polynomials, e^{ax}, cos(bx) and sin(bx) (rational a, b),
 *     including resonance.
 *  5. **Otherwise, numerically:** an initial value problem is integrated by Dormand–Prince.
 *
 * Conditions fix the constants: for a linear equation by solving the linear system they give, for a nonlinear one
 * through `solve::solve`. Every exact answer is substituted back into the equation (`verified`).
 * @code
 *   diffeq::solve_ode("y' = -2y; y(0) = 1").toString();   // "y = exp(-2 * x)"
 * @endcode
 * @throws std::invalid_argument if no method applies and the problem is not an initial value problem (or
 *         `allow_numeric` is false), or if the conditions can't be met; core::parse::ParseError for malformed text.
 */
OdeSolution solve_ode(const Problem& problem, const OdeOptions& options = {});

/** @brief Reads the problem with `parse_problem`, then solves it. @throws as `parse_problem` and `solve_ode`. */
OdeSolution solve_ode(const std::string& text, const OdeOptions& options = {});

} // namespace diffeq
} // namespace cppmath
