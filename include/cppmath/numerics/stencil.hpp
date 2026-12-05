#pragma once
#include <vector>

namespace cppmath {
namespace numerics {

/**
 * @brief Finite differences on a uniform grid: the building blocks of the method of lines and of Poisson solvers.
 *
 * The second difference is the hot loop of every explicit PDE solver, so it has SIMD paths (AVX on x86-64, NEON on
 * arm64) next to the scalar one, as `linalg::Vector` does: the vector path runs when `vectorize` is set and the
 * platform has it, and a scalar loop finishes the elements that don't fill a register.
 */

/**
 * @brief out[i] = (u[i−1] − 2 u[i] + u[i+1]) / h² for the interior points i = 1, ..., n − 2: the second derivative to
 *        O(h²). out[0] and out[n − 1] are left as they are (boundary conditions decide them).
 * @param vectorize use the SIMD path if the platform has one (the result is the same up to rounding).
 * @throws std::invalid_argument if out.size() != u.size(), or h is not positive.
 */
void second_difference(const std::vector<double>& u, std::vector<double>& out, double h, bool vectorize = true);

/** @brief Which first difference. */
enum class Difference {
    Central,   ///< (u[i+1] − u[i−1]) / 2h: second order
    Backward,  ///< (u[i] − u[i−1]) / h: first order; upwind for a positive speed
    Forward    ///< (u[i+1] − u[i]) / h: first order; upwind for a negative speed
};

/**
 * @brief out[i] = the first difference of `kind` at the interior points i = 1, ..., n − 2; the ends are left alone.
 * @throws std::invalid_argument if out.size() != u.size(), or h is not positive.
 */
void first_difference(const std::vector<double>& u, std::vector<double>& out, double h, Difference kind = Difference::Central);

} // namespace numerics
} // namespace cppmath
