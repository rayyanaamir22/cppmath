// Eigenvalues and matrix functions at work: a Markov chain's long-run behaviour, a cubic's roots, principal axes,
// and a linear ODE solved by exp(tA).
#include "cppmath/linalg/eigen.hpp"
#include "cppmath/linalg/matrix_functions.hpp"
#include <cmath>
#include <cstdio>

using namespace cppmath::linalg;
using M = Matrix<double>;

int main() {
    std::printf("== Power iteration: the long-run weather ==\n");
    // Column j holds the chances of tomorrow's weather given today's j (sunny, cloudy, rainy). The stationary
    // distribution is the eigenvector of the eigenvalue 1, which dominates for a chain like this one.
    const M weather{{0.7, 0.3, 0.2}, {0.2, 0.4, 0.3}, {0.1, 0.3, 0.5}};
    const EigenPair p = power_iteration(weather);
    double total = 0;
    for (std::size_t i = 0; i < 3; ++i) total += p.vector[i];
    std::printf("lambda = %.6f after %zu iterations; in the long run: sunny %.1f%%, cloudy %.1f%%, rainy %.1f%%\n\n",
                p.value, p.iterations, 100 * p.vector[0] / total, 100 * p.vector[1] / total, 100 * p.vector[2] / total);

    std::printf("== QR algorithm: the roots of x^3 - 2x - 5 (Wallis' cubic) as eigenvalues ==\n");
    // The companion matrix of x³ + a x² + b x + c has that polynomial as its characteristic polynomial.
    for (const auto& z : eigenvalues(M{{0, 2, 5}, {1, 0, 0}, {0, 1, 0}}))
        std::printf("  %+.12f %+.12f i\n", z.real(), z.imag());

    std::printf("\n== Jacobi: principal axes of the ellipse 5x^2 + 4xy + 2y^2 = 1 ==\n");
    const SymmetricEigen s = symmetric_eigen(M{{5, 2}, {2, 2}});
    for (std::size_t k = 0; k < 2; ++k)
        std::printf("  lambda = %g along (%+.4f, %+.4f): semi-axis 1/sqrt(lambda) = %.4f\n", s.values[k],
                    s.vectors(0, k), s.vectors(1, k), 1 / std::sqrt(s.values[k]));

    std::printf("\n== exp(tA): the oscillator x'' = -x as (x, v)' = [[0, 1], [-1, 0]] (x, v) ==\n");
    const M a{{0, 1}, {-1, 0}};
    for (double t : {0.5, 1.0, 3.0}) {
        const M e = expm(a * t);   // (x, v)(t) = exp(tA) (1, 0)
        std::printf("  t = %.1f: x = %+.12f (cos t = %+.12f)\n", t, e(0, 0), std::cos(t));
    }

    std::printf("\n== log: from a rotation back to its angle ==\n");
    const double theta = 2.5;
    const M r{{std::cos(theta), -std::sin(theta)}, {std::sin(theta), std::cos(theta)}};
    std::printf("  log(R) = [[%.3g, %.12f], [%.12f, %.3g]]  (angle %.1f)\n", logm(r)(0, 0), logm(r)(0, 1),
                logm(r)(1, 0), logm(r)(1, 1), theta);
    std::printf("  sqrt(R) rotates by %.12f\n", std::atan2(sqrtm(r)(1, 0), sqrtm(r)(0, 0)));
    return 0;
}
