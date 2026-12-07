// Expression templates against eager operators: r = a + b + c + d.
//  - eager: Vector::operator+ three times, three temporary vectors (allocate, write, read back);
//  - lazy:  lazy::evaluate(lazy::ref(a) + b + c + d), one loop and one allocation;
//  - loop:  the same loop written by hand, the best a library could do.
#include "cppmath/linalg/lazy.hpp"
#include "cppmath/utils/benchmark.hpp"
#include <cmath>
#include <cstdio>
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
} // namespace

int main() {
    std::printf("r = a + b + c + d; median of 21 runs (ms), each repeating the sum so a run takes ~1 ms or more\n\n");
    std::printf("%10s %10s %10s %10s %14s\n", "n", "eager", "lazy", "loop", "eager / lazy");
    for (std::size_t n : {100u, 10000u, 1000000u, 10000000u}) {
        const Vector a = filled(n, 0), b = filled(n, 1), c = filled(n, 2), d = filled(n, 3);
        const int reps = n <= 100 ? 20000 : n <= 10000 ? 200 : 1;
        const auto eager = measure([&] { for (int r = 0; r < reps; ++r) { Vector s = a + b + c + d; do_not_optimize(s); } }, 21);
        const auto lazy = measure([&] { for (int r = 0; r < reps; ++r) { Vector s = lazy::evaluate(lazy::ref(a) + b + c + d); do_not_optimize(s); } }, 21);
        const auto loop = measure([&] {
            for (int r = 0; r < reps; ++r) {
                Vector s(n);
                const double *pa = a.data(), *pb = b.data(), *pc = c.data(), *pd = d.data();
                double* ps = s.data();
                for (std::size_t i = 0; i < n; ++i) ps[i] = pa[i] + pb[i] + pc[i] + pd[i];
                do_not_optimize(s);
            }
        }, 21);
        std::printf("%10zu %10.4f %10.4f %10.4f %13.2fx\n", n, eager.median, lazy.median, loop.median, eager.median / lazy.median);
    }
    return 0;
}
