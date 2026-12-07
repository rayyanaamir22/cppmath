// Vector operations, scalar path against the SIMD path (utils/simd.hpp: NEON on arm64, AVX on x86-64 with -mavx).
//
// What to expect:
//  - add / sub / add_assign: at -O3 the compiler auto-vectorises the scalar loop itself, so the two paths are about
//    even; for large n both are limited by memory bandwidth anyway.
//  - dot product: the scalar loop is a chain of dependent floating-point additions the compiler may not reorder, so
//    it is neither vectorised nor pipelined. The SIMD path's four independent accumulators win clearly while the data
//    is in cache.
#include "cppmath/linalg/vector.hpp"
#include "cppmath/utils/benchmark.hpp"
#include "cppmath/utils/simd.hpp"
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

using namespace cppmath::linalg;
using cppmath::utils::do_not_optimize;
using cppmath::utils::measure;

namespace {
Vector filled(std::size_t n, double phase) {
    std::vector<double> v(n);
    for (std::size_t i = 0; i < n; ++i) v[i] = std::sin(phase + 0.001 * static_cast<double>(i));
    return Vector(v);
}

void row(const char* op, std::size_t n, int reps, const std::function<void(bool)>& f) {
    const auto scalar = measure([&] { for (int r = 0; r < reps; ++r) f(false); }, 21);
    const auto simd = measure([&] { for (int r = 0; r < reps; ++r) f(true); }, 21);
    std::printf("%-12s n = %8zu   scalar %9.4f ms   simd %9.4f ms   speed-up %.2fx\n", op, n, scalar.median,
                simd.median, scalar.median / simd.median);
}
} // namespace

int main() {
    std::printf("Vector: scalar vs SIMD (%s, %zu lanes); medians of 21 runs, each repeating the operation so a run "
                "takes ~1 ms or more\n\n", cppmath::utils::simd::isa, cppmath::utils::simd::lanes);
    for (std::size_t n : {1000u, 100000u, 10000000u}) {
        const int reps = n <= 1000 ? 2000 : n <= 100000 ? 20 : 1;
        const Vector a = filled(n, 0.0), b = filled(n, 1.0);
        Vector acc = a;
        row("add", n, reps, [&](bool v) { Vector c = a.vector_add(b, v); do_not_optimize(c); });
        row("add_assign", n, reps, [&](bool v) { acc.add_assign(b, v); do_not_optimize(acc); });
        row("dot", n, reps, [&](bool v) { double d = a.dot_product(b, v); do_not_optimize(d); });
        row("magnitude", n, reps, [&](bool v) { double d = a.magnitude(v); do_not_optimize(d); });
        std::printf("\n");
    }
    return 0;
}
