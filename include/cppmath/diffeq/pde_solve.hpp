#pragma once
#include "cppmath/diffeq/pde.hpp"
#include "cppmath/diffeq/pde_solution.hpp"
#include "cppmath/numerics/ode.hpp"
#include <limits>
#include <string>

namespace cppmath {
namespace diffeq {

/** @brief Choices for `solve_pde`. */
struct PdeSolveOptions {
    /// Which method to use.
    enum class Method {
        Auto,            ///< exact if a method applies, else numerical (see `solve_pde`)
        Exact,           ///< separation of variables or characteristics only; throw otherwise
        Lines,           ///< the method of lines with Dormand–Prince
        CrankNicolson    ///< Crank–Nicolson (linear, first order in time, Dirichlet or Neumann)
    };
    Method method = Method::Auto;  ///< which method
    std::size_t points = 101;      ///< grid points per space direction
    double end_time = std::numeric_limits<double>::quiet_NaN();  ///< evolution: integrate to here (NaN: the domain's end, else 1 past the start)
    double time_step = 0;          ///< Crank–Nicolson: the step (0: the grid spacing)
    std::size_t snapshots = 101;   ///< evolution: how many time levels the grid keeps
    unsigned terms = 400;          ///< series: how many coefficients to compute when they are numerical
    numerics::AdaptiveOptions tolerances = {1e-7, 1e-9};  ///< the method of lines' tolerances
    double tolerance = 1e-10;      ///< Poisson: stop when the residual is this small (relative)
    std::size_t max_iterations = 200000;  ///< Poisson: give up after this many sweeps
    PdeOptions reading;            ///< how `solve_pde(text)` reads the problem
};

/**
 * @brief Solves a PDE problem in two variables, exactly where a classical method applies and numerically otherwise.
 *
 * In order (with Method::Auto):
 *  1. **Characteristics,** for first-order equations: a u_t + b u_x = c u + d (exact; variable a, b through
 *     `solve_ode`), and u_t + a(u) u_x = 0 (an implicit answer u = f(x − a(u) t), and the time the characteristics
 *     first cross).
 *  2. **Separation of variables,** for the heat equation u_t = k u_xx and the wave equation u_tt = c² u_xx on an
 *     interval with homogeneous Dirichlet (or, for heat, Neumann) ends, and Laplace's equation on a rectangle with one
 *     nonzero side. Coefficients are exact for a finite combination of modes, in closed form when the integrals have
 *     antiderivatives, and by quadrature otherwise.
 *  3. **Numerical:** evolution equations u_t = F(x, t, u, u_x, u_xx) and u_tt = F(...) by the method of lines
 *     (Crank–Nicolson for linear equations first order in time, which are stiff for explicit methods; Dormand–Prince
 *     otherwise), and Poisson's equation by red–black SOR.
 * @throws std::invalid_argument if no method applies (a missing condition, an unbounded space domain, a mixed-type or
 *         higher-order equation), or the chosen method doesn't fit the problem; std::runtime_error if SOR doesn't
 *         converge or the integrator fails.
 */
PdeSolution solve_pde(const PdeProblem& problem, const PdeSolveOptions& options = {});

/** @brief Reads the problem with `parse_pde`, then solves it. @throws as `parse_pde` and `solve_pde`. */
PdeSolution solve_pde(const std::string& text, const PdeSolveOptions& options = {});

} // namespace diffeq
} // namespace cppmath
