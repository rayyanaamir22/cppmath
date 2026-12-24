#pragma once
#include "cppmath/linalg/matrix.hpp"
#include "cppmath/linalg/svd.hpp"
#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

/**
 * @brief The fundamental theorem of linear algebra: the four subspaces of a matrix, their dimensions, and their
 *        orthogonality.
 *
 * For a real m x n matrix A of rank r (G. Strang's statement, in three parts):
 *  1. **Dimensions.** The column space C(A) ⊆ ℝᵐ and the row space C(Aᵀ) ⊆ ℝⁿ both have dimension r. The null space
 *     N(A) ⊆ ℝⁿ has dimension n − r (the **rank–nullity theorem**), and the left null space N(Aᵀ) ⊆ ℝᵐ has m − r.
 *  2. **Orthogonality.** N(A) is the orthogonal complement of C(Aᵀ) in ℝⁿ, and N(Aᵀ) that of C(A) in ℝᵐ, so
 *     ℝⁿ = C(Aᵀ) ⊕ N(A) and ℝᵐ = C(A) ⊕ N(Aᵀ). (A x = 0 says x is orthogonal to every row.)
 *  3. **Orthonormal bases.** The SVD A = U Σ Vᵀ gives them all at once: v₁..v_r span C(Aᵀ), v_{r+1}..v_n span N(A),
 *     u₁..u_r span C(A), u_{r+1}..u_m span N(Aᵀ), and A v_k = σ_k u_k. So A maps the row space one-to-one onto the
 *     column space, and sends the null space to 0.
 *
 * `fundamental_subspaces` finds bases exactly from the reduced row echelon form, for exact coefficients (BigRational,
 * core::Rational). `orthonormal_subspaces` finds orthonormal bases numerically from the SVD.
 */
namespace cppmath {
namespace linalg {

/** @brief The reduced row echelon form R of a matrix, with its pivot columns. */
template <class T>
struct RowEchelon {
    Matrix<T> reduced;                ///< R: each pivot is 1, the only nonzero entry in its column, and pivots move right row by row
    std::vector<std::size_t> pivots;  ///< the pivot column of each nonzero row of R, ascending
    /// The rank: the number of pivots.
    std::size_t rank() const { return pivots.size(); }
};

/**
 * @brief The reduced row echelon form, by Gauss–Jordan elimination with exact arithmetic.
 *
 * Needs exact coefficients (`number_theory::BigRational`, `core::Rational`): any nonzero entry is a fine pivot then,
 * and the rank is exact. For floating point, use `svd` and its numerical rank instead.
 */
template <class T>
RowEchelon<T> row_echelon(Matrix<T> a) {
    static_assert(!std::is_floating_point<T>::value, "row_echelon needs exact coefficients; for doubles use svd");
    const std::size_t m = a.rows(), n = a.cols();
    RowEchelon<T> out;
    std::size_t r = 0;
    for (std::size_t col = 0; col < n && r < m; ++col) {
        std::size_t pivot = r;
        while (pivot < m && a(pivot, col) == T(0)) ++pivot;
        if (pivot == m) continue;   // no pivot here: a free column
        for (std::size_t j = 0; j < n; ++j) std::swap(a(r, j), a(pivot, j));
        const T lead = a(r, col);
        for (std::size_t j = 0; j < n; ++j) a(r, j) = a(r, j) / lead;
        for (std::size_t i = 0; i < m; ++i) {
            if (i == r || a(i, col) == T(0)) continue;
            const T factor = a(i, col);
            for (std::size_t j = 0; j < n; ++j) a(i, j) = a(i, j) - factor * a(r, j);
        }
        out.pivots.push_back(col);
        ++r;
    }
    out.reduced = std::move(a);
    return out;
}

/**
 * @brief Bases of the four fundamental subspaces of an m x n matrix (part 1 of the theorem).
 *
 * Invariant: the bases have r, r, n − r and m − r vectors, and each null-space vector is orthogonal to each row-space
 * vector (and likewise for the left null space and the column space).
 */
template <class T>
struct FundamentalSubspaces {
    std::size_t rows = 0;                      ///< m
    std::size_t cols = 0;                      ///< n
    std::size_t rank = 0;                      ///< r
    std::vector<std::vector<T>> column_space;  ///< C(A) ⊆ ℝᵐ: the pivot columns of A
    std::vector<std::vector<T>> row_space;     ///< C(Aᵀ) ⊆ ℝⁿ: the nonzero rows of R
    std::vector<std::vector<T>> null_space;    ///< N(A) ⊆ ℝⁿ: one special solution per free column
    std::vector<std::vector<T>> left_null_space;  ///< N(Aᵀ) ⊆ ℝᵐ: the special solutions of Aᵀ y = 0
    /// n − r, the dimension of the null space (rank–nullity: rank + nullity = n).
    std::size_t nullity() const { return cols - rank; }
};

namespace detail {
// The special solutions of A x = 0 from R: for each free column f, x_f = 1, x_p = -R(i, f) at pivot p of row i.
template <class T>
std::vector<std::vector<T>> special_solutions(const RowEchelon<T>& e, std::size_t n) {
    std::vector<bool> is_pivot(n, false);
    for (std::size_t p : e.pivots) is_pivot[p] = true;
    std::vector<std::vector<T>> out;
    for (std::size_t f = 0; f < n; ++f) {
        if (is_pivot[f]) continue;
        std::vector<T> x(n, T(0));
        x[f] = T(1);
        for (std::size_t i = 0; i < e.pivots.size(); ++i) x[e.pivots[i]] = -e.reduced(i, f);
        out.push_back(std::move(x));
    }
    return out;
}
} // namespace detail

/**
 * @brief The four subspaces of A, exactly, from its reduced row echelon form and that of Aᵀ.
 * @code
 *   // A = [[1, 2, 3], [2, 4, 6]]: rank 1, a 2-dimensional null space, a 1-dimensional left null space
 *   auto s = linalg::fundamental_subspaces(A);   // s.null_space = {(-2, 1, 0), (-3, 0, 1)}
 * @endcode
 * @throws std::invalid_argument if A is empty.
 */
template <class T>
FundamentalSubspaces<T> fundamental_subspaces(const Matrix<T>& a) {
    if (a.rows() == 0 || a.cols() == 0) throw std::invalid_argument("fundamental_subspaces: the matrix is empty");
    const std::size_t m = a.rows(), n = a.cols();
    const RowEchelon<T> e = row_echelon(a);
    FundamentalSubspaces<T> out;
    out.rows = m;
    out.cols = n;
    out.rank = e.rank();
    for (std::size_t p : e.pivots) {   // the pivot columns of A itself (R has the same dependencies, not the same columns)
        std::vector<T> c(m);
        for (std::size_t i = 0; i < m; ++i) c[i] = a(i, p);
        out.column_space.push_back(std::move(c));
    }
    for (std::size_t i = 0; i < e.rank(); ++i) {
        std::vector<T> row(n);
        for (std::size_t j = 0; j < n; ++j) row[j] = e.reduced(i, j);
        out.row_space.push_back(std::move(row));
    }
    out.null_space = detail::special_solutions(e, n);
    out.left_null_space = detail::special_solutions(row_echelon(a.transpose()), m);
    return out;
}

/** @brief Orthonormal bases of the four subspaces (part 3 of the theorem), as columns, from the SVD. */
struct OrthonormalSubspaces {
    std::size_t rank = 0;            ///< the numerical rank r
    Matrix<double> column_space;     ///< m x r: u₁..u_r
    Matrix<double> row_space;        ///< n x r: v₁..v_r
    Matrix<double> null_space;       ///< n x (n − r): v_{r+1}..v_n
    Matrix<double> left_null_space;  ///< m x (m − r): u_{r+1}..u_m
};

/**
 * @brief Orthonormal bases of the four subspaces, numerically, from `svd(a)` and its numerical rank.
 * @param tolerance singular values at or below it count as 0; negative means the default of `SVD::rank`.
 * @throws as `svd`.
 */
OrthonormalSubspaces orthonormal_subspaces(const Matrix<double>& a, double tolerance = -1);

} // namespace linalg
} // namespace cppmath
