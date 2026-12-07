// Matrix multiplication: each step from the textbook triple loop to a threaded, blocked SIMD kernel, at sizes 64 to
// 1024. Reports the median time and the rate in GFLOP/s (an n x n product is 2n³ floating-point operations).
#include "cppmath/linalg/matmul.hpp"
#include "cppmath/utils/benchmark.hpp"
#include "cppmath/utils/simd.hpp"
#include <cstdio>
#include <random>
#include <thread>

using namespace cppmath::linalg;
using cppmath::utils::do_not_optimize;
using cppmath::utils::measure;

namespace {
Matrix<double> random_matrix(std::size_t n, unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> d(-1, 1);
    Matrix<double> a(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) a(i, j) = d(gen);
    return a;
}
} // namespace

int main() {
    const unsigned cores = std::max(1u, std::thread::hardware_concurrency());
    std::printf("C = A * B, n x n doubles; SIMD = %s; median of the runs; GFLOP/s = 2n^3 / time\n\n", cppmath::utils::simd::isa);
    std::printf("%6s  %-22s %12s %10s\n", "n", "algorithm", "median ms", "GFLOP/s");
    struct Case { const char* name; MatmulAlgorithm algorithm; unsigned threads; };
    const Case cases[] = {{"naive", MatmulAlgorithm::Naive, 1},          {"reordered (i, k, j)", MatmulAlgorithm::Reordered, 1},
                          {"blocked", MatmulAlgorithm::Blocked, 1},      {"simd micro-kernel", MatmulAlgorithm::Simd, 1},
                          {"simd, all cores", MatmulAlgorithm::Simd, cores}};
    for (std::size_t n : {64u, 128u, 256u, 512u, 1024u}) {
        const Matrix<double> a = random_matrix(n, 1), b = random_matrix(n, 2);
        const double flops = 2.0 * n * n * n;
        for (const Case& c : cases) {
            const std::size_t runs = n <= 128 ? 51 : n <= 256 ? 15 : n <= 512 ? 7 : 3;
            const auto t = measure([&] { Matrix<double> r = multiply(a, b, c.algorithm, c.threads); do_not_optimize(r); }, runs);
            char label[48];
            std::snprintf(label, sizeof label, c.threads > 1 ? "%s (%u)" : "%s", c.name, c.threads);
            std::printf("%6zu  %-22s %12.3f %10.2f\n", n, label, t.median, flops / (t.median * 1e6));
        }
        std::printf("\n");
    }
    return 0;
}
