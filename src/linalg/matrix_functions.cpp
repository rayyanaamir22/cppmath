#include "cppmath/linalg/matrix_functions.hpp"
#include "cppmath/linalg/decomposition.hpp"
#include "cppmath/linalg/eigen.hpp"
#include "cppmath/linalg/matmul.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace cppmath {
namespace linalg {

namespace {
using M = Matrix<double>;

void require_square(const M& a, const char* who) {
    if (!a.is_square() || a.rows() == 0)
        throw std::invalid_argument(std::string(who) + ": needs a nonempty square matrix, got " +
                                    std::to_string(a.rows()) + "x" + std::to_string(a.cols()));
}

// ‖A‖∞, the largest row sum of |a_ij|.
double norm_inf(const M& a) {
    double best = 0;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        double row = 0;
        for (std::size_t j = 0; j < a.cols(); ++j) row += std::abs(a(i, j));
        best = std::max(best, row);
    }
    return best;
}

// The real principal square root and logarithm exist exactly when no eigenvalue is real and <= 0.
void require_principal(const M& a, const char* who) {
    const double scale = std::max(1.0, norm_inf(a));
    for (const auto& z : eigenvalues(a))
        if (std::abs(z.imag()) <= 1e-12 * scale && z.real() <= 1e-12 * scale)
            throw std::domain_error(std::string(who) + ": the matrix has an eigenvalue on the closed negative real axis (" +
                                    std::to_string(z.real()) + "), so it has no real principal " +
                                    (std::string(who) == "sqrtm" ? "square root" : "logarithm"));
}

// The nodes and weights of m-point Gauss–Legendre quadrature on [0, 1]. The nodes are the roots of the Legendre
// polynomial P_m, found by Newton's method from the classical estimates cos(π(i − 1/4)/(m + 1/2)); P_m and P_m' come
// from the three-term recurrence (k + 1) P_{k+1} = (2k + 1) x P_k − k P_{k−1}.
void gauss_legendre(std::size_t m, std::vector<double>& nodes, std::vector<double>& weights) {
    const double pi = std::acos(-1.0);
    nodes.assign(m, 0);
    weights.assign(m, 0);
    for (std::size_t i = 0; i < m; ++i) {
        double x = std::cos(pi * (i + 0.75) / (m + 0.5)), dp = 0;
        for (int it = 0; it < 100; ++it) {
            double p0 = 1, p1 = x;
            for (std::size_t k = 1; k < m; ++k) {
                const double p2 = ((2 * k + 1) * x * p1 - k * p0) / (k + 1);
                p0 = p1;
                p1 = p2;
            }
            dp = m * (x * p1 - p0) / (x * x - 1);   // P_m'(x), from P_m = p1 and P_{m−1} = p0
            const double step = p1 / dp;
            x -= step;
            if (std::abs(step) < 1e-16) break;
        }
        nodes[i] = (1 - x) / 2;                       // [−1, 1] → [0, 1]
        weights[i] = 1 / ((1 - x * x) * dp * dp);     // the usual 2 / ((1 − x²) P'²), halved for the interval
    }
}
} // namespace

Matrix<double> expm(const M& a) {
    require_square(a, "expm");
    const std::size_t n = a.rows();
    // Scale: ‖A / 2ˢ‖∞ <= 1/2.
    const double norm = norm_inf(a);
    const int s = norm > 0 ? std::max(0, static_cast<int>(std::floor(std::log2(norm))) + 2) : 0;
    const M x = a * std::ldexp(1.0, -s);

    // The [q/q] Padé approximant D⁻¹N with N = Σ c_k X^k and D = Σ (−1)^k c_k X^k,
    // c_k = (2q − k)! q! / ((2q)! k! (q − k)!), so c_k = c_{k−1} (q − k + 1) / (k (2q − k + 1)).
    constexpr int q = 6;
    M power = M::identity(n), numerator = M::identity(n), denominator = M::identity(n);
    double c = 1;
    for (int k = 1; k <= q; ++k) {
        c = c * (q - k + 1) / (k * (2.0 * q - k + 1));
        power = multiply(power, x);   // the blocked SIMD product: matrix products are most of the work here
        numerator = numerator + power * c;
        denominator = denominator + power * (k % 2 ? -c : c);
    }
    M f = LUDecomposition(denominator).solve(numerator);
    for (int k = 0; k < s; ++k) f = multiply(f, f);   // undo the scaling: exp(A) = exp(A / 2ˢ)^(2ˢ)
    return f;
}

namespace {
// Denman–Beavers, without the eigenvalue check (logm has already done it).
M sqrt_iteration(const M& a) {
    M y = a, z = M::identity(a.rows());
    for (int it = 0; it < 100; ++it) {
        const M y_inv = LUDecomposition(y).inverse(), z_inv = LUDecomposition(z).inverse();
        const M y_next = (y + z_inv) * 0.5;
        z = (z + y_inv) * 0.5;
        const double change = norm_inf(y_next - y), size = norm_inf(y_next);
        y = y_next;
        if (change <= 1e-15 * size) return y;
    }
    // Quadratic convergence normally takes well under 100 steps; an exactly converged Y can also stall at a change
    // of a few ε, so accept it if X² reproduces A.
    if (norm_inf(y * y - a) <= 1e-12 * std::max(1.0, norm_inf(a))) return y;
    throw std::domain_error("sqrtm: the Denman-Beavers iteration did not converge");
}
} // namespace

Matrix<double> sqrtm(const M& a) {
    require_square(a, "sqrtm");
    require_principal(a, "sqrtm");
    return sqrt_iteration(a);
}

Matrix<double> logm(const M& a) {
    require_square(a, "logm");
    require_principal(a, "logm");
    const std::size_t n = a.rows();
    const M identity = M::identity(n);

    // Inverse scaling: square roots until A^{1/2ᵏ} is within 1/4 of I. Each root halves the logarithm, so the
    // eigenvalues of log approach 0 and the Padé approximant below is accurate.
    M x = a;
    int k = 0;
    while (norm_inf(x - identity) > 0.25) {
        if (k == 64) throw std::domain_error("logm: the square roots did not approach the identity");
        x = sqrt_iteration(x);
        ++k;
    }

    // log(I + E) = ∫₀¹ E (I + tE)⁻¹ dt, by Gauss–Legendre. E and (I + tE) commute, so E (I + tE)⁻¹ = (I + tE)⁻¹ E,
    // which is one LU solve with E as the right-hand side.
    const M e = x - identity;
    std::vector<double> t, w;
    gauss_legendre(8, t, w);
    M log = M(n, n);
    for (std::size_t j = 0; j < t.size(); ++j) log = log + LUDecomposition(identity + e * t[j]).solve(e) * w[j];
    return log * std::ldexp(1.0, k);   // undo the square roots: log A = 2ᵏ log(A^{1/2ᵏ})
}

} // namespace linalg
} // namespace cppmath
