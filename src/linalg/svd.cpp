/**
 * @file svd.cpp
 * @brief The singular value decomposition by one-sided Jacobi rotations.
 */
#include "cppmath/linalg/svd.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace cppmath {
namespace linalg {

namespace {
const double EPS = std::numeric_limits<double>::epsilon();

// The SVD of a with rows >= cols: thin U (m x n, orthonormal columns where σ > 0), σ, and V (n x n).
void jacobi(Matrix<double> a, Matrix<double>& u, std::vector<double>& sigma, Matrix<double>& v) {
    const std::size_t m = a.rows(), n = a.cols();
    v = Matrix<double>(n, n, 0.0);
    for (std::size_t k = 0; k < n; ++k) v(k, k) = 1;
    for (int sweep = 0;; ++sweep) {
        if (sweep == 60) throw std::domain_error("svd: the Jacobi sweeps did not converge");
        bool rotated = false;
        for (std::size_t p = 0; p + 1 < n; ++p)
            for (std::size_t q = p + 1; q < n; ++q) {
                // The 2 x 2 Gram matrix of columns p and q: [alpha gamma; gamma beta].
                double alpha = 0, beta = 0, gamma = 0;
                for (std::size_t i = 0; i < m; ++i) {
                    alpha += a(i, p) * a(i, p);
                    beta += a(i, q) * a(i, q);
                    gamma += a(i, p) * a(i, q);
                }
                if (std::fabs(gamma) <= EPS * std::sqrt(alpha * beta) || gamma == 0) continue;   // already orthogonal
                rotated = true;
                // The rotation that diagonalises it, taken with the smaller angle for stability.
                const double zeta = (beta - alpha) / (2 * gamma);
                const double t = (zeta >= 0 ? 1.0 : -1.0) / (std::fabs(zeta) + std::sqrt(1 + zeta * zeta));
                const double c = 1 / std::sqrt(1 + t * t), s = c * t;
                for (std::size_t i = 0; i < m; ++i) {
                    const double x = a(i, p), y = a(i, q);
                    a(i, p) = c * x - s * y;
                    a(i, q) = s * x + c * y;
                }
                for (std::size_t i = 0; i < n; ++i) {
                    const double x = v(i, p), y = v(i, q);
                    v(i, p) = c * x - s * y;
                    v(i, q) = s * x + c * y;
                }
            }
        if (!rotated) break;
    }
    // The columns are orthogonal now: σ_k = |a_k|, u_k = a_k / σ_k. Sort descending, permuting V alike.
    std::vector<double> norms(n);
    for (std::size_t k = 0; k < n; ++k) {
        double s = 0;
        for (std::size_t i = 0; i < m; ++i) s += a(i, k) * a(i, k);
        norms[k] = std::sqrt(s);
    }
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y) { return norms[x] > norms[y]; });
    Matrix<double> sorted_v(n, n, 0.0);
    u = Matrix<double>(m, n, 0.0);
    sigma.assign(n, 0);
    for (std::size_t k = 0; k < n; ++k) {
        const std::size_t from = order[k];
        sigma[k] = norms[from];
        for (std::size_t i = 0; i < n; ++i) sorted_v(i, k) = v(i, from);
        if (norms[from] > 0)
            for (std::size_t i = 0; i < m; ++i) u(i, k) = a(i, from) / norms[from];
    }
    v = sorted_v;
}

// Columns 0..keep-1 of q are orthonormal (or zero, to be replaced): fill the rest by Gram-Schmidt against e_1, e_2, ...
// so that q is orthogonal. Twice-orthogonalised, so the result is orthonormal to rounding.
Matrix<double> completed(const Matrix<double>& q, std::size_t keep, std::size_t size) {
    Matrix<double> out(size, size, 0.0);
    std::size_t filled = 0;
    auto add = [&](std::vector<double> x) {
        for (int pass = 0; pass < 2; ++pass)
            for (std::size_t k = 0; k < filled; ++k) {
                double dot = 0;
                for (std::size_t i = 0; i < size; ++i) dot += out(i, k) * x[i];
                for (std::size_t i = 0; i < size; ++i) x[i] -= dot * out(i, k);
            }
        double norm = 0;
        for (double c : x) norm += c * c;
        norm = std::sqrt(norm);
        if (norm < 1e-8) return false;   // dependent on those already there
        for (std::size_t i = 0; i < size; ++i) out(i, filled) = x[i] / norm;
        ++filled;
        return true;
    };
    for (std::size_t k = 0; k < keep; ++k) {
        std::vector<double> x(size);
        for (std::size_t i = 0; i < size; ++i) x[i] = q(i, k);
        add(x);
    }
    for (std::size_t e = 0; e < size && filled < size; ++e) {
        std::vector<double> x(size, 0.0);
        x[e] = 1;
        add(x);
    }
    return out;
}
} // namespace

std::size_t SVD::rank(double tolerance) const {
    if (sigma.empty()) return 0;
    if (tolerance < 0) tolerance = static_cast<double>(std::max(u.rows(), v.rows())) * EPS * sigma.front();
    return static_cast<std::size_t>(std::count_if(sigma.begin(), sigma.end(), [&](double s) { return s > tolerance; }));
}

SVD svd(const Matrix<double>& a) {
    const std::size_t m = a.rows(), n = a.cols();
    if (m == 0 || n == 0) throw std::invalid_argument("svd: the matrix is empty");
    const bool tall = m >= n;   // Jacobi on the columns of the taller of A and Aᵀ; Aᵀ = V Σ Uᵀ swaps the roles
    Matrix<double> thin, small;
    std::vector<double> sigma;
    jacobi(tall ? a : a.transpose(), thin, sigma, small);
    SVD out;
    out.sigma = sigma;
    // The thin factor's columns for σ = 0 are zero; completing it keeps the others and fills an orthonormal rest.
    std::size_t positive = 0;
    while (positive < sigma.size() && sigma[positive] > 0) ++positive;
    const Matrix<double> full = completed(thin, positive, tall ? m : n);
    out.u = tall ? full : small;
    out.v = tall ? small : full;
    return out;
}

Matrix<double> pseudo_inverse(const Matrix<double>& a, double tolerance) {
    const SVD s = svd(a);
    const std::size_t r = s.rank(tolerance), m = a.rows(), n = a.cols();
    Matrix<double> out(n, m, 0.0);
    for (std::size_t k = 0; k < r; ++k)   // Σ_k v_k u_kᵀ / σ_k
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < m; ++j) out(i, j) += s.v(i, k) * s.u(j, k) / s.sigma[k];
    return out;
}

} // namespace linalg
} // namespace cppmath

#include "cppmath/linalg/subspaces.hpp"

namespace cppmath {
namespace linalg {

namespace {
// Columns [from, to) of q as a matrix.
Matrix<double> columns(const Matrix<double>& q, std::size_t from, std::size_t to) {
    Matrix<double> out(q.rows(), to - from, 0.0);
    for (std::size_t i = 0; i < q.rows(); ++i)
        for (std::size_t k = from; k < to; ++k) out(i, k - from) = q(i, k);
    return out;
}
} // namespace

OrthonormalSubspaces orthonormal_subspaces(const Matrix<double>& a, double tolerance) {
    const SVD s = svd(a);
    OrthonormalSubspaces out;
    out.rank = s.rank(tolerance);
    out.column_space = columns(s.u, 0, out.rank);
    out.left_null_space = columns(s.u, out.rank, a.rows());
    out.row_space = columns(s.v, 0, out.rank);
    out.null_space = columns(s.v, out.rank, a.cols());
    return out;
}

} // namespace linalg
} // namespace cppmath
