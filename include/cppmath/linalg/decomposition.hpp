#pragma once
#include "cppmath/linalg/matrix.hpp"
#include "cppmath/linalg/vector.hpp"
#include <cstddef>
#include <vector>

/**
 * @brief Matrix factorisations, and the solvers built on them.
 *
 * Each factorisation is a class: construct it once from a matrix (O(n³)), then solve against as many right-hand
 * sides as needed (O(n²) each). The free functions `solve`, `determinant`, `inverse` and `least_squares` are the
 * one-shot versions.
 *
 * | factorisation | for | gives |
 * |---|---|---|
 * | `LUDecomposition`: PA = LU | any square matrix | solve, determinant, inverse |
 * | `QRDecomposition`: A = QR | m x n, m >= n | least squares, and a stable square solve |
 * | `CholeskyDecomposition`: A = LLᵀ | symmetric positive-definite | solve at half LU's cost |
 */
namespace cppmath {
namespace linalg {

/**
 * @brief The LU factorisation with partial pivoting, PA = LU, of a square matrix.
 *
 * L is unit lower triangular, U upper triangular and P a permutation. At step k the row with the largest |entry|
 * in column k is swapped up to be the pivot, so every multiplier has |l_ik| <= 1, which keeps the rounding errors
 * of Gaussian elimination small in practice.
 *
 * The matrix is **numerically singular** when a pivot is at most n · ε · max|a_ij| in magnitude (ε the machine
 * epsilon): its columns are dependent to working precision. The factorisation still exists then, but `solve` and
 * `inverse` throw, and `determinant` is 0.
 *
 * Invariant: L and U are stored together in one n x n matrix (L's unit diagonal is implicit).
 */
class LUDecomposition {
public:
    /**
     * @brief Factorises `a`.
     * @throws std::invalid_argument if `a` is not square, or is empty.
     */
    explicit LUDecomposition(const Matrix<double>& a);

    /// The order n of the matrix.
    std::size_t size() const { return m_lu.rows(); }
    /// Whether a pivot was negligible (see the class comment).
    bool singular() const { return m_singular; }

    /** @brief L, unit lower triangular. */
    Matrix<double> lower() const;
    /** @brief U, upper triangular. */
    Matrix<double> upper() const;
    /** @brief The permutation as indices: row i of PA is row permutation()[i] of A. */
    const std::vector<std::size_t>& permutation() const { return m_perm; }
    /** @brief P as a matrix, so that P * A == lower() * upper() up to rounding. */
    Matrix<double> permutation_matrix() const;

    /** @brief det A = sign(P) · Π u_kk; exactly 0 if the matrix is numerically singular. */
    double determinant() const;

    /**
     * @brief The x with A x = b, by forward substitution (L y = P b), then back substitution (U x = y).
     * @throws std::invalid_argument if b.size() != size(); std::domain_error if A is singular.
     */
    Vector solve(const Vector& b) const;

    /**
     * @brief The X with A X = B, column by column.
     * @throws std::invalid_argument if b.rows() != size(); std::domain_error if A is singular.
     */
    Matrix<double> solve(const Matrix<double>& b) const;

    /** @brief A⁻¹, by solving A X = I. @throws std::domain_error if A is singular. */
    Matrix<double> inverse() const;

private:
    Matrix<double> m_lu;               // U on and above the diagonal, L's multipliers below it
    std::vector<std::size_t> m_perm;   // row i of PA is row m_perm[i] of A
    int m_sign = 1;                    // the sign of P: (−1)^(number of swaps)
    bool m_singular = false;

    void require_regular() const;
};

/**
 * @brief The QR factorisation by Householder reflections, A = QR, of an m x n matrix with m >= n.
 *
 * Q is m x m orthogonal and R is m x n upper triangular (its rows below n are 0). Q is never formed while
 * factorising: it is the product H₀ H₁ … H_{n−1} of reflections H_k = I − 2 v_k v_kᵀ (|v_k| = 1), and only the v_k
 * are kept. Each H_k zeroes column k below the diagonal. Because reflections are orthogonal, the method doesn't
 * magnify errors, so it is the stable way to solve least-squares problems: min |Ax − b| comes from R x = (Qᵀ b)[0..n)
 * without forming AᵀA, which would square the condition number.
 *
 * A is **rank deficient** when some |r_kk| <= max(m, n) · ε · max|a_ij|. Without column pivoting the diagonal of R is
 * only a test for full rank, not a way to count the rank.
 */
class QRDecomposition {
public:
    /**
     * @brief Factorises `a`.
     * @throws std::invalid_argument if `a` is empty or has fewer rows than columns.
     */
    explicit QRDecomposition(const Matrix<double>& a);

    /// The number of rows m.
    std::size_t rows() const { return m_r.rows(); }
    /// The number of columns n.
    std::size_t cols() const { return m_r.cols(); }
    /// Whether every |r_kk| is above the tolerance (see the class comment).
    bool full_rank() const { return m_full_rank; }

    /** @brief Q, m x m orthogonal (QᵀQ = I). */
    Matrix<double> q() const;
    /** @brief R, m x n upper triangular. */
    const Matrix<double>& r() const { return m_r; }

    /** @brief Qᵀ b, by applying the reflections in turn (O(mn), without forming Q). @throws std::invalid_argument if b.size() != rows(). */
    Vector apply_qt(const Vector& b) const;

    /**
     * @brief The x minimising |A x − b| (the exact solution if A is square and regular).
     * @throws std::invalid_argument if b.size() != rows(); std::domain_error if A is rank deficient.
     */
    Vector least_squares(const Vector& b) const;

private:
    Matrix<double> m_r;                        // R
    std::vector<std::vector<double>> m_v;      // m_v[k]: the unit vector of H_k, on rows k..m−1 (empty: H_k = I)
    bool m_full_rank = true;
};

/**
 * @brief The Cholesky factorisation A = L Lᵀ of a symmetric positive-definite matrix, L lower triangular with a
 *        positive diagonal.
 *
 * It exists exactly when A is symmetric positive-definite (xᵀAx > 0 for x ≠ 0), so attempting it is also the
 * cheapest test for that. It costs n³/3 flops, half of LU, and needs no pivoting. Covariance matrices, normal
 * equations and the stiffness matrices of finite elements are of this kind.
 */
class CholeskyDecomposition {
public:
    /**
     * @brief Factorises `a`.
     * @throws std::invalid_argument if `a` is empty, not square, or not symmetric (to a relative 1e-12);
     *         std::domain_error if it is not positive-definite (a diagonal entry of L would be the square root of a
     *         number <= 0).
     */
    explicit CholeskyDecomposition(const Matrix<double>& a);

    /// The order n of the matrix.
    std::size_t size() const { return m_l.rows(); }
    /** @brief L, lower triangular with a positive diagonal. */
    const Matrix<double>& lower() const { return m_l; }
    /** @brief det A = Π l_kk². */
    double determinant() const;
    /** @brief The x with A x = b (L y = b, then Lᵀ x = y). @throws std::invalid_argument if b.size() != size(). */
    Vector solve(const Vector& b) const;

private:
    Matrix<double> m_l;
};

/**
 * @brief The x with A x = b for a square A, by `LUDecomposition`.
 * @throws std::invalid_argument if A is not square or the sizes differ; std::domain_error if A is singular.
 */
Vector solve(const Matrix<double>& a, const Vector& b);

/** @brief det A, by `LUDecomposition`. @throws std::invalid_argument if A is not square or is empty. */
double determinant(const Matrix<double>& a);

/** @brief A⁻¹, by `LUDecomposition`. @throws std::invalid_argument if A is not square; std::domain_error if it is singular. */
Matrix<double> inverse(const Matrix<double>& a);

/**
 * @brief The x minimising |A x − b|, by `QRDecomposition`: the least-squares fit of an overdetermined system.
 * @throws std::invalid_argument if A has fewer rows than columns or the sizes differ; std::domain_error if A is
 *         rank deficient.
 */
Vector least_squares(const Matrix<double>& a, const Vector& b);

} // namespace linalg
} // namespace cppmath
