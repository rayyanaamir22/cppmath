#include "cppmath/linalg/decomposition.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

namespace cppmath {
namespace linalg {

namespace {
constexpr double eps = std::numeric_limits<double>::epsilon();

double max_abs(const Matrix<double>& a) {
    double m = 0;
    for (std::size_t i = 0; i < a.rows(); ++i)
        for (std::size_t j = 0; j < a.cols(); ++j) m = std::max(m, std::abs(a(i, j)));
    return m;
}

std::string shape(const Matrix<double>& a) { return std::to_string(a.rows()) + "x" + std::to_string(a.cols()); }

void require_size(std::size_t got, std::size_t want, const char* who) {
    if (got != want)
        throw std::invalid_argument(std::string(who) + ": right-hand side of size " + std::to_string(got) +
                                    " for a system of size " + std::to_string(want));
}
} // namespace

// ---- LU ---------------------------------------------------------------------------------------------------------

LUDecomposition::LUDecomposition(const Matrix<double>& a) : m_lu(a), m_perm(a.rows()) {
    if (!a.is_square() || a.rows() == 0)
        throw std::invalid_argument("LUDecomposition: needs a nonempty square matrix, got " + shape(a));
    const std::size_t n = a.rows();
    std::iota(m_perm.begin(), m_perm.end(), 0);
    const double tolerance = n * eps * max_abs(a);

    for (std::size_t k = 0; k < n; ++k) {
        // Partial pivoting: bring the largest |entry| of column k (at or below row k) up to row k.
        std::size_t p = k;
        for (std::size_t i = k + 1; i < n; ++i)
            if (std::abs(m_lu(i, k)) > std::abs(m_lu(p, k))) p = i;
        if (p != k) {
            for (std::size_t j = 0; j < n; ++j) std::swap(m_lu(k, j), m_lu(p, j));   // swaps L's multipliers too
            std::swap(m_perm[k], m_perm[p]);
            m_sign = -m_sign;
        }
        const double pivot = m_lu(k, k);
        if (std::abs(pivot) <= tolerance) {
            // The rest of column k is negligible as well (it was the largest): nothing to eliminate.
            m_singular = true;
            continue;
        }
        // Eliminate below the pivot. The multiplier l_ik is kept where the zero would go.
        for (std::size_t i = k + 1; i < n; ++i) {
            const double l = m_lu(i, k) / pivot;
            m_lu(i, k) = l;
            if (l == 0) continue;
            for (std::size_t j = k + 1; j < n; ++j) m_lu(i, j) -= l * m_lu(k, j);
        }
    }
}

Matrix<double> LUDecomposition::lower() const {
    const std::size_t n = size();
    Matrix<double> l = Matrix<double>::identity(n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < i; ++j) l(i, j) = m_lu(i, j);
    return l;
}

Matrix<double> LUDecomposition::upper() const {
    const std::size_t n = size();
    Matrix<double> u(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = i; j < n; ++j) u(i, j) = m_lu(i, j);
    return u;
}

Matrix<double> LUDecomposition::permutation_matrix() const {
    Matrix<double> p(size(), size());
    for (std::size_t i = 0; i < size(); ++i) p(i, m_perm[i]) = 1;
    return p;
}

double LUDecomposition::determinant() const {
    if (m_singular) return 0;
    double d = m_sign;
    for (std::size_t k = 0; k < size(); ++k) d *= m_lu(k, k);
    return d;
}

void LUDecomposition::require_regular() const {
    if (m_singular) throw std::domain_error("LUDecomposition: the matrix is singular");
}

Vector LUDecomposition::solve(const Vector& b) const {
    require_size(b.size(), size(), "LUDecomposition::solve");
    require_regular();
    const std::size_t n = size();
    // L y = P b: forward substitution (L has a unit diagonal, so no division).
    std::vector<double> x(n);
    for (std::size_t i = 0; i < n; ++i) {
        double s = b[m_perm[i]];
        for (std::size_t j = 0; j < i; ++j) s -= m_lu(i, j) * x[j];
        x[i] = s;
    }
    // U x = y: back substitution, in place.
    for (std::size_t i = n; i-- > 0;) {
        double s = x[i];
        for (std::size_t j = i + 1; j < n; ++j) s -= m_lu(i, j) * x[j];
        x[i] = s / m_lu(i, i);
    }
    return Vector(x);
}

Matrix<double> LUDecomposition::solve(const Matrix<double>& b) const {
    require_size(b.rows(), size(), "LUDecomposition::solve");
    require_regular();
    Matrix<double> x(b.rows(), b.cols());
    for (std::size_t c = 0; c < b.cols(); ++c) {
        Vector column(b.rows());
        for (std::size_t i = 0; i < b.rows(); ++i) column[i] = b(i, c);
        const Vector solved = solve(column);
        for (std::size_t i = 0; i < b.rows(); ++i) x(i, c) = solved[i];
    }
    return x;
}

Matrix<double> LUDecomposition::inverse() const { return solve(Matrix<double>::identity(size())); }

// ---- QR ---------------------------------------------------------------------------------------------------------

QRDecomposition::QRDecomposition(const Matrix<double>& a) : m_r(a) {
    const std::size_t m = a.rows(), n = a.cols();
    if (m == 0 || n == 0 || m < n)
        throw std::invalid_argument("QRDecomposition: needs a nonempty matrix with at least as many rows as columns, got " +
                                    shape(a));
    const double tolerance = std::max(m, n) * eps * max_abs(a);
    m_v.resize(n);
    std::vector<double> w;   // wᵀ = vᵀ R, reused across steps

    for (std::size_t k = 0; k < n; ++k) {
        // x = column k from row k down. H_k maps x to alpha e_1, with |alpha| = |x|.
        double norm = 0;
        for (std::size_t i = k; i < m; ++i) norm += m_r(i, k) * m_r(i, k);
        norm = std::sqrt(norm);
        if (norm <= tolerance) {
            m_full_rank = false;       // the column is already negligible on and below the diagonal: H_k = I
            for (std::size_t i = k + 1; i < m; ++i) m_r(i, k) = 0;
            continue;
        }
        // alpha takes the sign opposite to x_0, so v = x − alpha e_1 adds two numbers of the same sign in its first
        // entry: no cancellation, however close x is to a multiple of e_1.
        const double alpha = m_r(k, k) > 0 ? -norm : norm;
        std::vector<double> v(m - k);
        for (std::size_t i = k; i < m; ++i) v[i - k] = m_r(i, k);
        v[0] -= alpha;
        double vnorm = 0;
        for (double e : v) vnorm += e * e;
        vnorm = std::sqrt(vnorm);
        for (double& e : v) e /= vnorm;

        // R[k.., k..] -= 2 v wᵀ with wᵀ = vᵀ R[k.., k..]. Both passes run along rows, because R is stored row-major:
        // accumulating w one row of R at a time (rather than one column dot product per j) reads memory in order,
        // which made this about 4x faster at n = 400 (bench_decomposition). Column k becomes (alpha, 0, ..., 0).
        w.assign(n - k, 0);
        for (std::size_t i = k; i < m; ++i) {
            const double vi = v[i - k];
            for (std::size_t j = k; j < n; ++j) w[j - k] += vi * m_r(i, j);
        }
        for (std::size_t i = k; i < m; ++i) {
            const double f = 2 * v[i - k];
            for (std::size_t j = k; j < n; ++j) m_r(i, j) -= f * w[j - k];
        }
        m_r(k, k) = alpha;
        for (std::size_t i = k + 1; i < m; ++i) m_r(i, k) = 0;
        m_v[k] = std::move(v);
    }
}

Vector QRDecomposition::apply_qt(const Vector& b) const {
    require_size(b.size(), rows(), "QRDecomposition::apply_qt");
    // Qᵀ = H_{n−1} … H_1 H_0 (each H_k is symmetric), so the reflections apply in order k = 0, 1, ...
    Vector y(b);
    for (std::size_t k = 0; k < m_v.size(); ++k) {
        const auto& v = m_v[k];
        if (v.empty()) continue;
        double dot = 0;
        for (std::size_t i = 0; i < v.size(); ++i) dot += v[i] * y[k + i];
        for (std::size_t i = 0; i < v.size(); ++i) y[k + i] -= 2 * dot * v[i];
    }
    return y;
}

Matrix<double> QRDecomposition::q() const {
    // Q = H_0 H_1 … H_{n−1} I: apply the reflections to the identity, last one first.
    const std::size_t m = rows();
    Matrix<double> out = Matrix<double>::identity(m);
    std::vector<double> w(m);
    for (std::size_t k = m_v.size(); k-- > 0;) {
        const auto& v = m_v[k];
        if (v.empty()) continue;
        std::fill(w.begin(), w.end(), 0.0);   // wᵀ = vᵀ out[k.., :], then out[k.., :] -= 2 v wᵀ, both along rows
        for (std::size_t i = 0; i < v.size(); ++i)
            for (std::size_t j = 0; j < m; ++j) w[j] += v[i] * out(k + i, j);
        for (std::size_t i = 0; i < v.size(); ++i)
            for (std::size_t j = 0; j < m; ++j) out(k + i, j) -= 2 * v[i] * w[j];
    }
    return out;
}

Vector QRDecomposition::least_squares(const Vector& b) const {
    require_size(b.size(), rows(), "QRDecomposition::least_squares");
    if (!m_full_rank) throw std::domain_error("QRDecomposition::least_squares: the matrix is rank deficient");
    // |Ax − b| = |Rx − Qᵀb| since Q is orthogonal; the last m − n rows of R are 0, so the best x solves the top n
    // rows exactly, and the residual is the rest of Qᵀb.
    const Vector y = apply_qt(b);
    const std::size_t n = cols();
    std::vector<double> x(n);
    for (std::size_t i = n; i-- > 0;) {
        double s = y[i];
        for (std::size_t j = i + 1; j < n; ++j) s -= m_r(i, j) * x[j];
        x[i] = s / m_r(i, i);
    }
    return Vector(x);
}

// ---- Cholesky ---------------------------------------------------------------------------------------------------

CholeskyDecomposition::CholeskyDecomposition(const Matrix<double>& a) : m_l(a.rows(), a.cols()) {
    if (!a.is_square() || a.rows() == 0)
        throw std::invalid_argument("CholeskyDecomposition: needs a nonempty square matrix, got " + shape(a));
    const std::size_t n = a.rows();
    const double scale = max_abs(a);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < i; ++j)
            if (std::abs(a(i, j) - a(j, i)) > 1e-12 * scale)
                throw std::invalid_argument("CholeskyDecomposition: the matrix is not symmetric");

    // Column by column (the Cholesky–Crout order): l_jj = sqrt(a_jj − Σ_k l_jk²), then
    // l_ij = (a_ij − Σ_k l_ik l_jk) / l_jj below it. Only the lower triangle of A is read.
    for (std::size_t j = 0; j < n; ++j) {
        double d = a(j, j);
        for (std::size_t k = 0; k < j; ++k) d -= m_l(j, k) * m_l(j, k);
        if (d <= n * eps * scale)
            throw std::domain_error("CholeskyDecomposition: the matrix is not positive-definite");
        const double ljj = std::sqrt(d);
        m_l(j, j) = ljj;
        for (std::size_t i = j + 1; i < n; ++i) {
            double s = a(i, j);
            for (std::size_t k = 0; k < j; ++k) s -= m_l(i, k) * m_l(j, k);
            m_l(i, j) = s / ljj;
        }
    }
}

double CholeskyDecomposition::determinant() const {
    double d = 1;
    for (std::size_t k = 0; k < size(); ++k) d *= m_l(k, k) * m_l(k, k);
    return d;
}

Vector CholeskyDecomposition::solve(const Vector& b) const {
    require_size(b.size(), size(), "CholeskyDecomposition::solve");
    const std::size_t n = size();
    std::vector<double> x(n);
    for (std::size_t i = 0; i < n; ++i) {   // L y = b
        double s = b[i];
        for (std::size_t k = 0; k < i; ++k) s -= m_l(i, k) * x[k];
        x[i] = s / m_l(i, i);
    }
    for (std::size_t i = n; i-- > 0;) {     // Lᵀ x = y; (Lᵀ)_ik = l_ki
        double s = x[i];
        for (std::size_t k = i + 1; k < n; ++k) s -= m_l(k, i) * x[k];
        x[i] = s / m_l(i, i);
    }
    return Vector(x);
}

// ---- one-shot versions ------------------------------------------------------------------------------------------

Vector solve(const Matrix<double>& a, const Vector& b) { return LUDecomposition(a).solve(b); }
double determinant(const Matrix<double>& a) { return LUDecomposition(a).determinant(); }
Matrix<double> inverse(const Matrix<double>& a) { return LUDecomposition(a).inverse(); }
Vector least_squares(const Matrix<double>& a, const Vector& b) { return QRDecomposition(a).least_squares(b); }

} // namespace linalg
} // namespace cppmath
