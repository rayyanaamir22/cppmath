#pragma once
#include "cppmath/linalg/matrix.hpp"
#include "cppmath/linalg/vector.hpp"
#include <complex>
#include <cstddef>
#include <vector>

/**
 * @brief Eigenvalues and eigenvectors of dense real matrices.
 *
 * | function | finds | method |
 * |---|---|---|
 * | `power_iteration` | the dominant eigenpair (largest \|λ\|) | repeated multiplication by A |
 * | `inverse_iteration` | the eigenpair nearest a shift σ | power iteration on (A − σI)⁻¹, by LU |
 * | `eigenvalues` | all eigenvalues, complex ones included | Hessenberg reduction, then Francis double-shift QR |
 * | `symmetric_eigen` | all eigenpairs of a symmetric matrix | cyclic Jacobi rotations |
 */
namespace cppmath {
namespace linalg {

/** @brief An eigenvalue λ with a unit eigenvector v (A v = λ v), and how many iterations found it. */
struct EigenPair {
    double value = 0;            ///< λ
    Vector vector;               ///< v, with |v| = 1 and its largest-magnitude component positive
    std::size_t iterations = 0;  ///< iterations used
};

/**
 * @brief The dominant eigenpair by power iteration: x ← A x / |A x| converges to the eigenvector of the eigenvalue of
 *        largest magnitude, at the rate |λ₂ / λ₁| per step.
 *
 * Stops when the residual |A v − λ v| <= tolerance · max(1, |λ|).
 * @throws std::invalid_argument if `a` is empty or not square; std::domain_error if it hasn't converged after
 *         `max_iterations`, which happens when no eigenvalue strictly dominates (λ and −λ, or a complex pair, of the
 *         largest magnitude: a rotation, for example).
 */
EigenPair power_iteration(const Matrix<double>& a, double tolerance = 1e-12, std::size_t max_iterations = 10000);

/**
 * @brief The eigenpair whose eigenvalue is nearest `shift`, by inverse iteration: power iteration with (A − σI)⁻¹,
 *        whose dominant eigenvalue is 1 / (λ − σ) for the λ nearest σ. One LU factorisation serves every step.
 *
 * The eigenvalue is the Rayleigh quotient vᵀAv. If σ is exactly an eigenvalue, A − σI is singular, and σ is moved by
 * a relative 1e-10 first.
 * @throws std::invalid_argument if `a` is empty or not square; std::domain_error if it hasn't converged (two
 *         eigenvalues equally near σ, or a complex pair nearest it).
 */
EigenPair inverse_iteration(const Matrix<double>& a, double shift, double tolerance = 1e-12,
                            std::size_t max_iterations = 1000);

/**
 * @brief Every eigenvalue of a real square matrix, with complex conjugate pairs, by the QR algorithm.
 *
 * 1. **Hessenberg reduction:** Householder similarity transforms zero A below its first subdiagonal (O(n³), once). The
 *    eigenvalues don't change, and each QR step on a Hessenberg matrix costs O(n²) instead of O(n³).
 * 2. **Francis double-shift QR steps:** each step is equivalent to two QR steps shifted by the eigenvalues of the
 *    trailing 2 x 2 block, but done in real arithmetic even when those shifts are a complex pair. It is carried out
 *    implicitly, by chasing a small "bulge" down the subdiagonal with 3 x 3 reflections.
 * 3. **Deflation:** when a subdiagonal entry becomes negligible the matrix splits; a 1 x 1 block at the bottom is a
 *    real eigenvalue, a 2 x 2 block gives a real or complex pair.
 *
 * Sorted by decreasing real part, and within a conjugate pair the positive imaginary part first.
 * @throws std::invalid_argument if `a` is empty or not square; std::domain_error if the iteration fails to converge
 *         (30 · max(10, n) steps in all, as LAPACK allows, which doesn't happen in practice).
 */
std::vector<std::complex<double>> eigenvalues(const Matrix<double>& a);

/** @brief The eigen-decomposition A = V diag(values) Vᵀ of a symmetric matrix. */
struct SymmetricEigen {
    std::vector<double> values;   ///< the eigenvalues, ascending
    Matrix<double> vectors;       ///< orthogonal; column k is a unit eigenvector for values[k]
};

/**
 * @brief All eigenvalues and an orthonormal basis of eigenvectors of a symmetric matrix, by the cyclic Jacobi method.
 *
 * Each Jacobi rotation zeroes one off-diagonal pair a_pq = a_qp, which lowers the sum of the squares off the
 * diagonal by 2 a_pq². Sweeping over all pairs repeatedly drives A to a diagonal matrix (quadratically, near the end),
 * and the product of the rotations is V. Slower than tridiagonal QR for large n, but simple and very accurate, even
 * for small eigenvalues.
 * @throws std::invalid_argument if `a` is empty, not square or not symmetric (to a relative 1e-12);
 *         std::domain_error if 100 sweeps don't converge.
 */
SymmetricEigen symmetric_eigen(const Matrix<double>& a);

} // namespace linalg
} // namespace cppmath
