#pragma once
#include "cppmath/linalg/vector.hpp"
#include <cstddef>
#include <functional>
#include <limits>
#include <vector>

namespace cppmath {
namespace numerics {

/**
 * @brief The right-hand side of a first-order system Y' = F(t, Y), with the state Y a vector.
 *
 * A higher-order equation becomes such a system by order reduction (y'' = -y is Y = (y, y'), F = (Y1, -Y0)), and a
 * PDE discretised in space (the method of lines) is one with many components.
 */
using OdeFunction = std::function<linalg::Vector(double t, const linalg::Vector& y)>;

/**
 * @brief The computed solution of an initial value problem: the states at the steps the solver took.
 *
 * Invariant: `times`, `states` and `derivatives` have the same length (at least 1), and `times` is strictly
 * monotonic (increasing, or decreasing when integrating backwards). `derivatives[i]` is F(times[i], states[i]), which
 * is what `at` interpolates with.
 */
struct Trajectory {
    std::vector<double> times;               ///< t_0, t_1, ..., in the direction of integration
    std::vector<linalg::Vector> states;      ///< Y at each time
    std::vector<linalg::Vector> derivatives; ///< F(t, Y) at each time
    std::size_t evaluations = 0;             ///< how many times F was called: the cost of the solve
    std::size_t rejected = 0;                ///< adaptive steps that failed the error test and were retried

    /// The last state.
    const linalg::Vector& final_state() const { return states.back(); }
    /**
     * @brief Y(t) between steps, by cubic Hermite interpolation of the states and derivatives at the two
     *        neighbouring steps (exact at the steps; error O(h^4) between them).
     * @throws std::out_of_range if t is outside the integrated interval.
     */
    linalg::Vector at(double t) const;
};

/**
 * @brief Explicit Euler: Y_{n+1} = Y_n + h F(t_n, Y_n), with `steps` equal steps from t0 to t1. First order: halving
 *        h halves the error. For teaching and comparison.
 * @throws std::invalid_argument if steps is 0.
 */
Trajectory euler(const OdeFunction& f, double t0, const linalg::Vector& y0, double t1, std::size_t steps);

/**
 * @brief The classical fourth-order Runge–Kutta method, with `steps` equal steps: four evaluations of F per step,
 *        error O(h^4).
 * @throws std::invalid_argument if steps is 0.
 */
Trajectory rk4(const OdeFunction& f, double t0, const linalg::Vector& y0, double t1, std::size_t steps);

/** @brief Tolerances and limits for `dormand_prince`. */
struct AdaptiveOptions {
    double rtol = 1e-8;   ///< relative tolerance per component
    double atol = 1e-10;  ///< absolute tolerance per component (matters where a component is near 0)
    double initial_step = 0;  ///< the first step's size; 0 chooses one from the scale of Y and F
    double max_step = std::numeric_limits<double>::infinity();  ///< a cap on |h|
    std::size_t max_steps = 100000;  ///< accepted steps before giving up
};

/**
 * @brief The adaptive Dormand–Prince 5(4) method (the one behind MATLAB's ode45 and SciPy's RK45).
 *
 * Each step computes a fifth-order solution and an embedded fourth-order one from the same seven stages; their
 * difference estimates the local error. The step is accepted when that error, measured component-wise against
 * atol + rtol |y|, has RMS at most 1, and the next step is scaled by 0.9 err^(-1/5) (within [0.2, 5]). The last stage
 * is F at the new point, so it is reused as the next step's first stage ("first same as last"): six evaluations
 * per step. Integrates backwards if t1 < t0.
 * @throws std::invalid_argument for non-positive tolerances; std::runtime_error if max_steps is exceeded or the step
 *         size underflows (a singularity, or a stiff problem: see the diffeq plan).
 */
Trajectory dormand_prince(const OdeFunction& f, double t0, const linalg::Vector& y0, double t1,
                          const AdaptiveOptions& options = {});

} // namespace numerics
} // namespace cppmath
