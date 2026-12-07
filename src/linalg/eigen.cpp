#include "cppmath/linalg/eigen.hpp"
#include "cppmath/linalg/decomposition.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>

namespace cppmath {
namespace linalg {

namespace {
constexpr double eps = std::numeric_limits<double>::epsilon();

void require_square(const Matrix<double>& a, const char* who) {
    if (!a.is_square() || a.rows() == 0)
        throw std::invalid_argument(std::string(who) + ": needs a nonempty square matrix, got " +
                                    std::to_string(a.rows()) + "x" + std::to_string(a.cols()));
}

// v / |v|, with the largest-magnitude component made positive (an eigenvector is only defined up to sign).
Vector unit(const Vector& v) {
    const double norm = v.magnitude();
    std::size_t big = 0;
    for (std::size_t i = 1; i < v.size(); ++i)
        if (std::abs(v[i]) > std::abs(v[big])) big = i;
    return v * ((v[big] < 0 ? -1.0 : 1.0) / norm);
}

// A fixed pseudo-random start: deterministic, and (almost surely) not orthogonal to the eigenvector sought.
Vector start_vector(std::size_t n) {
    std::mt19937 gen(12345);
    std::uniform_real_distribution<double> d(-1, 1);
    Vector x(n);
    for (std::size_t i = 0; i < n; ++i) x[i] = d(gen);
    return unit(x);
}

// For a unit x: λ = xᵀAx (the Rayleigh quotient) and whether |Ax − λx| is within the tolerance.
bool converged(const Matrix<double>& a, const Vector& x, double tolerance, double& lambda) {
    const Vector ax = a * x;
    lambda = x.dot_product(ax);
    return (ax - x * lambda).magnitude() <= tolerance * std::max(1.0, std::abs(lambda));
}
} // namespace

// ---- power and inverse iteration ------------------------------------------------------------------------------

EigenPair power_iteration(const Matrix<double>& a, double tolerance, std::size_t max_iterations) {
    require_square(a, "power_iteration");
    Vector x = start_vector(a.rows());
    for (std::size_t it = 1; it <= max_iterations; ++it) {
        double lambda;
        if (converged(a, x, tolerance, lambda)) return {lambda, x, it};
        const Vector y = a * x;
        // A x = 0 would have converged above (λ = 0, zero residual), so y is nonzero here.
        x = unit(y);
    }
    throw std::domain_error("power_iteration: no convergence; is there a single eigenvalue of largest magnitude?");
}

EigenPair inverse_iteration(const Matrix<double>& a, double shift, double tolerance, std::size_t max_iterations) {
    require_square(a, "inverse_iteration");
    const std::size_t n = a.rows();
    auto shifted = [&](double s) {
        Matrix<double> b = a;
        for (std::size_t i = 0; i < n; ++i) b(i, i) -= s;
        return LUDecomposition(b);
    };
    LUDecomposition lu = shifted(shift);
    if (lu.singular()) lu = shifted(shift + 1e-10 * std::max(1.0, std::abs(shift)));   // σ is an eigenvalue: nudge it
    Vector x = start_vector(n);
    for (std::size_t it = 1; it <= max_iterations; ++it) {
        x = unit(lu.solve(x));
        double lambda;
        if (converged(a, x, tolerance, lambda)) return {lambda, x, it};
    }
    throw std::domain_error("inverse_iteration: no convergence; are two eigenvalues equally near the shift?");
}

// ---- the QR algorithm -----------------------------------------------------------------------------------------

namespace {
// A reflection P = I − 2vvᵀ with P x = ∓|x| e₁, for a short x (2 or 3 entries); false if x = 0 (then P = I).
bool reflector(const double* x, std::size_t len, double* v) {
    double norm = 0;
    for (std::size_t i = 0; i < len; ++i) norm += x[i] * x[i];
    norm = std::sqrt(norm);
    if (norm == 0) return false;
    const double alpha = x[0] > 0 ? -norm : norm;   // the sign that avoids cancellation in v₀ = x₀ − α
    for (std::size_t i = 0; i < len; ++i) v[i] = x[i];
    v[0] -= alpha;
    double vnorm = 0;
    for (std::size_t i = 0; i < len; ++i) vnorm += v[i] * v[i];
    vnorm = std::sqrt(vnorm);
    for (std::size_t i = 0; i < len; ++i) v[i] /= vnorm;
    return true;
}

// H ← Q ᵀ A Q with H upper Hessenberg (zero below the first subdiagonal). Step k reflects column k below the
// subdiagonal onto it; applying the same reflection on the right (a similarity) keeps the eigenvalues, and touches
// only columns k+1.., so the zeros already made in columns < k stay.
Matrix<double> hessenberg(Matrix<double> h) {
    const std::size_t n = h.rows();
    std::vector<double> x, v, w;
    for (std::size_t k = 0; k + 2 < n; ++k) {
        const std::size_t len = n - k - 1;
        x.assign(len, 0);
        v.assign(len, 0);
        for (std::size_t i = 0; i < len; ++i) x[i] = h(k + 1 + i, k);
        if (!reflector(x.data(), len, v.data())) continue;
        // From the left, on rows k+1..: H -= 2 v (vᵀ H), with wᵀ = vᵀ H accumulated along rows (H is row-major), as
        // in QRDecomposition.
        w.assign(n - k, 0);
        for (std::size_t i = 0; i < len; ++i)
            for (std::size_t j = k; j < n; ++j) w[j - k] += v[i] * h(k + 1 + i, j);
        for (std::size_t i = 0; i < len; ++i)
            for (std::size_t j = k; j < n; ++j) h(k + 1 + i, j) -= 2 * v[i] * w[j - k];
        for (std::size_t i = 0; i < n; ++i) {   // from the right: columns k+1..
            double dot = 0;
            for (std::size_t j = 0; j < len; ++j) dot += h(i, k + 1 + j) * v[j];
            for (std::size_t j = 0; j < len; ++j) h(i, k + 1 + j) -= 2 * dot * v[j];
        }
        for (std::size_t i = k + 2; i < n; ++i) h(i, k) = 0;   // exactly, rather than rounding noise
    }
    return h;
}

// The eigenvalues of [[a, b], [c, d]]: (a + d)/2 ± sqrt(((a − d)/2)² + bc).
void two_by_two(double a, double b, double c, double d, std::vector<std::complex<double>>& out) {
    const double mid = (a + d) / 2, half = (a - d) / 2, disc = half * half + b * c;
    if (disc >= 0) {
        // The root with the larger magnitude first, then the other from the determinant: λ₁λ₂ = ad − bc. Computing
        // both as mid ± sqrt would lose the smaller one to cancellation when |mid| ≈ sqrt.
        const double big = mid + std::copysign(std::sqrt(disc), mid);
        out.emplace_back(big, 0);
        out.emplace_back(big != 0 ? (a * d - b * c) / big : mid - std::sqrt(disc), 0);
    } else {
        const double im = std::sqrt(-disc);
        out.emplace_back(mid, im);
        out.emplace_back(mid, -im);
    }
}

// One Francis double-shift step on the unreduced Hessenberg block H[lo..hi, lo..hi] (hi − lo >= 2), with shifts whose
// sum is s and product t. The first column of (H − σ₁I)(H − σ₂I) = H² − sH + tI has only three nonzeros, (x, y, z);
// a reflection mapping it to a multiple of e₁, applied as a similarity, creates a bulge below the subdiagonal, and
// further reflections chase it down and off the bottom, restoring the Hessenberg form. By the implicit Q theorem the
// result is what the two shifted QR steps would give, though complex σ never appear.
void francis_step(Matrix<double>& h, std::size_t lo, std::size_t hi, double s, double t) {
    double x = h(lo, lo) * h(lo, lo) + h(lo, lo + 1) * h(lo + 1, lo) - s * h(lo, lo) + t;
    double y = h(lo + 1, lo) * (h(lo, lo) + h(lo + 1, lo + 1) - s);
    double z = h(lo + 1, lo) * h(lo + 2, lo + 1);
    for (std::size_t k = lo; k < hi; ++k) {
        const std::size_t len = k + 2 <= hi ? 3 : 2;   // the last reflection, at the bottom, is 2 x 2
        const double col[3] = {x, y, z};
        double v[3];
        if (reflector(col, len, v)) {
            const std::size_t first_col = k == lo ? lo : k - 1;
            for (std::size_t j = first_col; j <= hi; ++j) {   // rows k..k+len−1, from the left
                double dot = 0;
                for (std::size_t i = 0; i < len; ++i) dot += v[i] * h(k + i, j);
                for (std::size_t i = 0; i < len; ++i) h(k + i, j) -= 2 * dot * v[i];
            }
            const std::size_t last_row = std::min(k + 3, hi);
            for (std::size_t i = lo; i <= last_row; ++i) {   // columns k..k+len−1, from the right
                double dot = 0;
                for (std::size_t j = 0; j < len; ++j) dot += h(i, k + j) * v[j];
                for (std::size_t j = 0; j < len; ++j) h(i, k + j) -= 2 * dot * v[j];
            }
            if (k > lo) {   // the bulge entries this reflection annihilated
                h(k + 1, k - 1) = 0;
                if (len == 3) h(k + 2, k - 1) = 0;
            }
        }
        if (k + 1 < hi) {   // the next reflection's vector: column k, from row k+1 down
            x = h(k + 1, k);
            y = h(k + 2, k);
            z = k + 3 <= hi ? h(k + 3, k) : 0;
        }
    }
}
} // namespace

std::vector<std::complex<double>> eigenvalues(const Matrix<double>& a) {
    require_square(a, "eigenvalues");
    const std::size_t n = a.rows();
    Matrix<double> h = hessenberg(a);
    double norm = 0;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) norm = std::max(norm, std::abs(h(i, j)));

    std::vector<std::complex<double>> out;
    std::ptrdiff_t hi = static_cast<std::ptrdiff_t>(n) - 1;
    // Iteration budget, as LAPACK's: 30 · max(10, n) steps in all. Most eigenvalues deflate in 2-4 steps, but the
    // members of a Jordan block (a defective, repeated eigenvalue) converge only linearly.
    std::size_t budget = 30 * std::max<std::size_t>(10, n);
    int its = 0;   // steps since the last deflation
    while (hi >= 0) {
        // The bottom of the active block: the lowest negligible subdiagonal entry splits the matrix there.
        std::ptrdiff_t lo = hi;
        for (; lo > 0; --lo) {
            double scale = std::abs(h(lo - 1, lo - 1)) + std::abs(h(lo, lo));
            if (scale == 0) scale = norm;
            if (std::abs(h(lo, lo - 1)) <= eps * scale) {
                h(lo, lo - 1) = 0;
                break;
            }
        }
        if (lo == hi) {   // a 1 x 1 block: a real eigenvalue
            out.emplace_back(h(hi, hi), 0);
            hi -= 1;
            its = 0;
        } else if (lo == hi - 1) {   // a 2 x 2 block: a real or complex pair
            two_by_two(h(hi - 1, hi - 1), h(hi - 1, hi), h(hi, hi - 1), h(hi, hi), out);
            hi -= 2;
            its = 0;
        } else {
            if (budget-- == 0) throw std::domain_error("eigenvalues: the QR iteration did not converge");
            ++its;
            double s = h(hi - 1, hi - 1) + h(hi, hi);
            double t = h(hi - 1, hi - 1) * h(hi, hi) - h(hi - 1, hi) * h(hi, hi - 1);
            if (its % 10 == 0) {
                // An exceptional shift breaks the rare cycles where the standard shifts make no progress (e.g. a
                // permutation matrix): shifts of magnitude w = |h_{n,n−1}| + |h_{n−1,n−2}|, unrelated to the block.
                const double w = std::abs(h(hi, hi - 1)) + std::abs(h(hi - 1, hi - 2));
                s = 1.5 * w;
                t = w * w;
            }
            francis_step(h, static_cast<std::size_t>(lo), static_cast<std::size_t>(hi), s, t);
        }
    }
    std::sort(out.begin(), out.end(), [](const std::complex<double>& p, const std::complex<double>& q) {
        return p.real() != q.real() ? p.real() > q.real() : p.imag() > q.imag();
    });
    return out;
}

// ---- symmetric: Jacobi ------------------------------------------------------------------------------------------

SymmetricEigen symmetric_eigen(const Matrix<double>& input) {
    require_square(input, "symmetric_eigen");
    const std::size_t n = input.rows();
    double frob = 0, biggest = 0;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) frob += input(i, j) * input(i, j), biggest = std::max(biggest, std::abs(input(i, j)));
    frob = std::sqrt(frob);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < i; ++j)
            if (std::abs(input(i, j) - input(j, i)) > 1e-12 * biggest)
                throw std::invalid_argument("symmetric_eigen: the matrix is not symmetric");

    Matrix<double> a = input;
    Matrix<double> v = Matrix<double>::identity(n);
    bool done = false;
    for (int sweep = 0; sweep < 100 && !done; ++sweep) {
        double off = 0;
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = p + 1; q < n; ++q) off += a(p, q) * a(p, q);
        if (std::sqrt(off) <= eps * frob) {
            done = true;
            break;
        }
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = p + 1; q < n; ++q) {
                const double apq = a(p, q);
                if (apq == 0) continue;
                // The rotation angle θ with tan 2θ = 2a_pq / (a_qq − a_pp) zeroes a_pq. t = tan θ is taken as the
                // smaller root of t² + 2t·cot 2θ − 1 = 0, so |θ| <= π/4: the rotation moves A as little as possible.
                const double theta = (a(q, q) - a(p, p)) / (2 * apq);
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::abs(theta) + std::sqrt(theta * theta + 1));
                const double c = 1 / std::sqrt(t * t + 1), s = t * c;
                for (std::size_t k = 0; k < n; ++k) {   // A ← A J (columns p, q)
                    const double akp = a(k, p), akq = a(k, q);
                    a(k, p) = c * akp - s * akq;
                    a(k, q) = s * akp + c * akq;
                }
                for (std::size_t k = 0; k < n; ++k) {   // A ← Jᵀ A (rows p, q)
                    const double apk = a(p, k), aqk = a(q, k);
                    a(p, k) = c * apk - s * aqk;
                    a(q, k) = s * apk + c * aqk;
                }
                a(p, q) = a(q, p) = 0;
                for (std::size_t k = 0; k < n; ++k) {   // V ← V J
                    const double vkp = v(k, p), vkq = v(k, q);
                    v(k, p) = c * vkp - s * vkq;
                    v(k, q) = s * vkp + c * vkq;
                }
            }
    }
    if (!done) {
        double off = 0;
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = p + 1; q < n; ++q) off += a(p, q) * a(p, q);
        if (std::sqrt(off) > eps * frob) throw std::domain_error("symmetric_eigen: the Jacobi sweeps did not converge");
    }

    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t i, std::size_t j) { return a(i, i) < a(j, j); });
    SymmetricEigen out{std::vector<double>(n), Matrix<double>(n, n)};
    for (std::size_t k = 0; k < n; ++k) {
        out.values[k] = a(order[k], order[k]);
        for (std::size_t i = 0; i < n; ++i) out.vectors(i, k) = v(i, order[k]);
    }
    return out;
}

} // namespace linalg
} // namespace cppmath
