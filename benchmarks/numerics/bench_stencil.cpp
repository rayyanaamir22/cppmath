// The second-difference stencil, scalar against SIMD (NEON on arm64, AVX on x86-64): the inner loop of explicit
// PDE solvers.
//
// A lesson this benchmark teaches: at -O3 clang auto-vectorises the "scalar" loop itself, so the two paths come out
// about even. Built with -fno-vectorize -fno-slp-vectorize (true scalar code), the hand-written NEON path is about 2x
// faster on an M-series chip. The explicit path is there to show what the compiler does, and for compilers that don't.
#include "cppmath/numerics/stencil.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

namespace {
volatile double sink;

double median_ms(const std::vector<double>& u, std::vector<double>& out, bool vectorize) {
    std::vector<double> ms;
    for (int run = 0; run < 31; ++run) {
        auto start = std::chrono::steady_clock::now();
        for (int rep = 0; rep < 20; ++rep) cppmath::numerics::second_difference(u, out, 1e-3, vectorize);
        auto stop = std::chrono::steady_clock::now();
        sink = out[out.size() / 2];
        ms.push_back(std::chrono::duration<double, std::milli>(stop - start).count());
    }
    std::sort(ms.begin(), ms.end());
    return ms[ms.size() / 2];
}
} // namespace

int main() {
    std::printf("second_difference, 20 applications, median of 31 runs (ms)\n");
    for (std::size_t n : {1000u, 100000u, 1000000u}) {
        std::vector<double> u(n), out(n);
        for (std::size_t i = 0; i < n; ++i) u[i] = std::sin(0.001 * static_cast<double>(i));
        const double scalar = median_ms(u, out, false), simd = median_ms(u, out, true);
        std::printf("n = %8zu   scalar %8.3f   simd %8.3f   speed-up %.2fx\n", n, scalar, simd, scalar / simd);
    }
    return 0;
}
