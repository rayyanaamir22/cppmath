// Work against precision: how many evaluations of F each method needs to reach a given accuracy. Fixed-step RK4 at
// a range of step counts against adaptive Dormand-Prince at a range of tolerances, on two problems with exact answers.
#include "cppmath/numerics/ode.hpp"
#include <chrono>
#include <cmath>
#include <cstdio>

using cppmath::linalg::Vector;
using namespace cppmath::numerics;

namespace {
struct Problem {
    const char* name;
    OdeFunction f;
    Vector y0;
    double end;
    double exact;   // y(end), first component
};

void table(const Problem& p) {
    std::printf("\n%s, y(%g) (error | F evaluations | microseconds)\n", p.name, p.end);
    std::printf("  RK4, fixed steps               Dormand-Prince, adaptive\n");
    std::size_t steps = 8;
    double rtol = 1e-3;
    for (int row = 0; row < 8; ++row, steps *= 2, rtol /= 10) {
        auto t0 = std::chrono::steady_clock::now();
        const Trajectory a = rk4(p.f, 0, p.y0, p.end, steps);
        auto t1 = std::chrono::steady_clock::now();
        AdaptiveOptions o;
        o.rtol = rtol;
        o.atol = rtol * 1e-3;
        const Trajectory b = dormand_prince(p.f, 0, p.y0, p.end, o);
        auto t2 = std::chrono::steady_clock::now();
        std::printf("  %9.2e %7zu %8.1f      %9.2e %7zu %8.1f   (rtol %.0e)\n", std::fabs(a.final_state()[0] - p.exact),
                    a.evaluations, std::chrono::duration<double, std::micro>(t1 - t0).count(),
                    std::fabs(b.final_state()[0] - p.exact), b.evaluations,
                    std::chrono::duration<double, std::micro>(t2 - t1).count(), rtol);
    }
}
} // namespace

int main() {
    table({"harmonic oscillator y'' = -y over 10 periods", [](double, const Vector& y) { return Vector{y[1], -y[0]}; },
           Vector{1, 0}, 20 * M_PI, 1.0});
    // Logistic growth y' = y (1 - y), y(0) = 0.01: y = 1 / (1 + 99 e^{-t}). Slow, then fast, then flat again: where
    // adaptive steps pay off.
    table({"logistic y' = y(1 - y)", [](double, const Vector& y) { return Vector{y[0] * (1 - y[0])}; }, Vector{0.01}, 20,
           1 / (1 + 99 * std::exp(-20.0))});
    return 0;
}
