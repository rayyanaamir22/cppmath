#pragma once
#include <vector>

namespace cppmath {
namespace linalg {

/**
 * @brief Solves a tridiagonal system by the Thomas algorithm (Gaussian elimination without pivoting): O(n).
 *
 * Row i reads lower[i] x[i−1] + diag[i] x[i] + upper[i] x[i+1] = rhs[i]; lower[0] and upper[n−1] are ignored. Implicit
 * schemes for 1-D PDEs (Crank–Nicolson) solve one such system per time step. Without pivoting the method is stable
 * for diagonally dominant matrices, which those schemes produce.
 * @return x.
 * @throws std::invalid_argument if the four vectors differ in size or are empty; std::domain_error on a zero pivot
 *         (the elimination would divide by 0).
 */
std::vector<double> solve_tridiagonal(const std::vector<double>& lower, const std::vector<double>& diag,
                                      const std::vector<double>& upper, const std::vector<double>& rhs);

} // namespace linalg
} // namespace cppmath
