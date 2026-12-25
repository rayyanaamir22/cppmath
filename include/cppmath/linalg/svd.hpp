#pragma once
#include "cppmath/linalg/matrix.hpp"
#include <cstddef>
#include <vector>

/**
 * @brief The singular value decomposition A = U Σ Vᵀ of a real m x n matrix.
 */
namespace cppmath {
namespace linalg {

/**
 * @brief A = U Σ Vᵀ with U (m x m) and V (n x n) orthogonal and Σ (m x n) diagonal, σ₁ ≥ σ₂ ≥ ... ≥ 0.
 *
 * Geometrically, A takes the orthonormal basis v₁, ..., v_n of ℝⁿ to σ₁u₁, ..., σ_r u_r, 0, ..., 0: A v_k = σ_k u_k.
 * The first r columns of V and U span the row and column spaces, and the rest span the null and left null spaces
 * (see `linalg/subspaces.hpp`).
 */
struct SVD {
    Matrix<double> u;                 ///< m x m, orthogonal: the left singular vectors as columns
    std::vector<double> sigma;        ///< the min(m, n) singular values, descending
    Matrix<double> v;                 ///< n x n, orthogonal: the right singular vectors as columns

    /**
     * @brief The numerical rank: the number of σ_k above `tolerance`.
     * @param tolerance a negative value (the default) means max(m, n) · ε · σ₁, the size of rounding in A.
     */
    std::size_t rank(double tolerance = -1) const;
};

/**
 * @brief The SVD by one-sided Jacobi rotations (Hestenes' method).
 *
 * Rotations of pairs of columns of A (for m ≥ n; of Aᵀ otherwise) make all columns mutually orthogonal; their norms
 * are then the singular values, the normalised columns the left singular vectors, and the product of the rotations is
 * V. Like the Jacobi eigenvalue method (`symmetric_eigen`) it is slower than Golub–Kahan for large matrices, but
 * simple and accurate even for tiny singular values. U is completed to an orthogonal m x m matrix by Gram–Schmidt
 * against the standard basis, so its last m − r columns span the left null space.
 * @throws std::invalid_argument if `a` is empty; std::domain_error if 60 sweeps don't converge.
 */
SVD svd(const Matrix<double>& a);

/**
 * @brief The Moore–Penrose pseudo-inverse A⁺ = V Σ⁺ Uᵀ (n x m), inverting the singular values above `tolerance`.
 *
 * A⁺ b is the least-squares solution of A x = b of smallest norm, also when A is rank deficient.
 * @param tolerance as for `SVD::rank`.
 * @throws as `svd`.
 */
Matrix<double> pseudo_inverse(const Matrix<double>& a, double tolerance = -1);

} // namespace linalg
} // namespace cppmath
