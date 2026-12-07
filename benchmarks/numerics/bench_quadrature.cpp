// Work against precision for the quadrature rules: how many evaluations of f each rule needs for a given accuracy,
// on a smooth integrand and on one with a sharp peak. The point of the comparison: Gauss rules make the most of every
// evaluation on smooth functions, and adaptive rules spend evaluations only where the function needs them.
#include "cppmath/numerics/quadrature.hpp"
#include "cppmath/utils/benchmark.hpp"
#include <cmath>
#include <cstdio>
#include <functional>

using namespace cppmath::numerics;

namespace {
struct Integrand {
    const char* name;
    RealFunction f;
    double a, b, exact;
};

void report(const char* rule, std::size_t evaluations, double value, double exact, double ms) {
    std::printf("  %-26s %8zu evaluations   error %9.2e   %9.4f ms\n", rule, evaluations, std::abs(value - exact), ms);
}
} // namespace

int main() {
    const Integrand cases[] = {
        {"exp(x) on [0, 1] (smooth)", [](double x) { return std::exp(x); }, 0, 1, std::exp(1.0) - 1},
        {"1/(1e-4 + x^2) on [-1, 1] (a peak of width 0.01)", [](double x) { return 1 / (1e-4 + x * x); }, -1, 1,
         2 * std::atan(100.0) / 1e-2},
    };
    std::printf("Quadrature: evaluations of f against the error reached; times are medians of 15 runs\n");
    for (const Integrand& c : cases) {
        std::printf("\n%s\n", c.name);
        std::size_t calls = 0;
        const RealFunction counted = [&](double x) { ++calls; return c.f(x); };
        auto fixed = [&](const char* rule, std::function<double()> run) {
            calls = 0;
            const double v = run();
            const std::size_t n = calls;
            const auto t = cppmath::utils::measure([&] { double r = run(); cppmath::utils::do_not_optimize(r); });
            report(rule, n, v, c.exact, t.median);
        };
        for (std::size_t n : {16u, 256u, 4096u}) {
            char label[40];
            std::snprintf(label, sizeof label, "trapezoid, n = %zu", n);
            fixed(label, [&] { return trapezoid(counted, c.a, c.b, n); });
            std::snprintf(label, sizeof label, "simpson, n = %zu", n);
            fixed(label, [&] { return simpson(counted, c.a, c.b, n); });
        }
        for (std::size_t n : {5u, 10u, 20u, 80u}) {
            char label[40];
            std::snprintf(label, sizeof label, "gauss_legendre, n = %zu", n);
            fixed(label, [&] { return gauss_legendre(counted, c.a, c.b, n); });
        }
        for (double tol : {1e-6, 1e-10}) {
            char label[40];
            std::snprintf(label, sizeof label, "adaptive_simpson, %.0e", tol);
            fixed(label, [&] { return adaptive_simpson(counted, c.a, c.b, tol).value; });
            std::snprintf(label, sizeof label, "gauss_kronrod, %.0e", tol);
            fixed(label, [&] { return gauss_kronrod(counted, c.a, c.b, tol).value; });
        }
    }
    return 0;
}
