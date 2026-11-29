// Batch Horner evaluation: one polynomial at many points, scalar vs SIMD.
#include "cppmath/algebra/polynomial.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

using cppmath::algebra::Polynomial;
using cppmath::algebra::evaluate_many;

namespace {
volatile double sink;  // results are written here so the work can't be optimised away

struct Timing { double min, median; };

Timing time_it(const Polynomial<double>& p, const std::vector<double>& xs, bool vectorize) {
    std::vector<double> ms;
    for (int run = 0; run < 25; ++run) {
        auto start = std::chrono::steady_clock::now();
        std::vector<double> ys = evaluate_many(p, xs, vectorize);
        auto stop = std::chrono::steady_clock::now();
        sink = ys[ys.size() / 2];
        ms.push_back(std::chrono::duration<double, std::milli>(stop - start).count());
    }
    std::sort(ms.begin(), ms.end());
    return {ms.front(), ms[ms.size() / 2]};
}
} // namespace

int main() {
    const std::size_t n = 200000;
    std::vector<double> xs(n);
    for (std::size_t i = 0; i < n; ++i) xs[i] = -1.0 + 2.0 * static_cast<double>(i) / static_cast<double>(n);
    std::printf("evaluate_many, %zu points, 25 runs, milliseconds (min / median)\n", n);
    for (std::size_t degree : {4u, 16u, 64u}) {
        std::vector<double> c(degree + 1);
        for (std::size_t i = 0; i <= degree; ++i) c[i] = 1.0 / static_cast<double>(i + 1);
        Polynomial<double> p(c);
        Timing scalar = time_it(p, xs, false), simd = time_it(p, xs, true);
        std::printf("degree %2zu  scalar %7.3f / %7.3f   simd %7.3f / %7.3f   speed-up %.1fx\n", degree,
                    scalar.min, scalar.median, simd.min, simd.median, scalar.median / simd.median);
    }
}
