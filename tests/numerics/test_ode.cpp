#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <cmath>
#include "cppmath/numerics/ode.hpp"

using cppmath::linalg::Vector;
using namespace cppmath::numerics;

namespace {
const OdeFunction growth = [](double, const Vector& y) { return Vector{y[0]}; };                // y' = y
const OdeFunction oscillator = [](double, const Vector& y) { return Vector{y[1], -y[0]}; };     // y'' = -y

double error_at_1(Trajectory (*method)(const OdeFunction&, double, const Vector&, double, std::size_t), std::size_t n) {
    return std::fabs(method(growth, 0, Vector{1}, 1, n).final_state()[0] - std::exp(1.0));
}
}

TEST_CASE("fixed steps: the observed order of convergence") {
    // Halving h divides the error by 2^p for a method of order p.
    const double euler_ratio = error_at_1(euler, 200) / error_at_1(euler, 400);
    const double rk4_ratio = error_at_1(rk4, 20) / error_at_1(rk4, 40);
    CHECK(std::log2(euler_ratio) == doctest::Approx(1).epsilon(0.05));
    CHECK(std::log2(rk4_ratio) == doctest::Approx(4).epsilon(0.05));
    const Trajectory t = rk4(growth, 0, Vector{1}, 1, 10);
    CHECK(t.times.size() == 11);
    CHECK(t.times.back() == 1.0);
    CHECK(t.evaluations == 41);
    CHECK_THROWS_AS(rk4(growth, 0, Vector{1}, 1, 0), std::invalid_argument);
}

TEST_CASE("Dormand-Prince meets its tolerance") {
    for (double rtol : {1e-4, 1e-7, 1e-10}) {
        AdaptiveOptions o;
        o.rtol = rtol;
        o.atol = rtol * 1e-2;
        const Trajectory t = dormand_prince([](double, const Vector& y) { return Vector{-y[0]}; }, 0, Vector{1}, 5, o);
        CHECK(std::fabs(t.final_state()[0] - std::exp(-5.0)) <= 50 * rtol * std::exp(-5.0) + o.atol * 50);
    }
    // Tighter tolerances take more steps.
    AdaptiveOptions loose, tight;
    loose.rtol = 1e-4;
    tight.rtol = 1e-10;
    CHECK(dormand_prince(oscillator, 0, Vector{1, 0}, 10, loose).times.size() <
          dormand_prince(oscillator, 0, Vector{1, 0}, 10, tight).times.size());
}

TEST_CASE("the harmonic oscillator: phase and energy over many periods") {
    const double T = 20 * M_PI;   // ten periods
    const Trajectory t = dormand_prince(oscillator, 0, Vector{1, 0}, T);
    CHECK(t.final_state()[0] == doctest::Approx(1).epsilon(1e-6));
    CHECK(std::fabs(t.final_state()[1]) < 1e-6);
    for (const auto& s : t.states) CHECK(s[0] * s[0] + s[1] * s[1] == doctest::Approx(1).epsilon(1e-6));
}

TEST_CASE("Van der Pol: a nonlinear limit cycle") {
    const double mu = 1;
    const OdeFunction vdp = [mu](double, const Vector& y) { return Vector{y[1], mu * (1 - y[0] * y[0]) * y[1] - y[0]}; };
    const Trajectory coarse = dormand_prince(vdp, 0, Vector{2, 0}, 20);
    AdaptiveOptions fine;
    fine.rtol = 1e-11;
    fine.atol = 1e-13;
    const Trajectory reference = dormand_prince(vdp, 0, Vector{2, 0}, 20, fine);
    CHECK(coarse.final_state()[0] == doctest::Approx(reference.final_state()[0]).epsilon(1e-5));
    // The cycle's amplitude is about 2.
    double peak = 0;
    for (const auto& s : reference.states) peak = std::max(peak, std::fabs(s[0]));
    CHECK(peak == doctest::Approx(2.0).epsilon(0.02));
}

TEST_CASE("dense output and backwards integration") {
    const Trajectory t = dormand_prince(oscillator, 0, Vector{1, 0}, 6);
    for (double s = 0; s <= 6; s += 0.137) CHECK(t.at(s)[0] == doctest::Approx(std::cos(s)).epsilon(1e-5));
    CHECK(t.at(t.times[3])[0] == t.states[3][0]);   // exact at the steps
    CHECK_THROWS_AS(t.at(7), std::out_of_range);

    const Trajectory back = dormand_prince(growth, 1, Vector{std::exp(1.0)}, 0);
    CHECK(back.final_state()[0] == doctest::Approx(1).epsilon(1e-7));
    CHECK(back.at(0.5)[0] == doctest::Approx(std::exp(0.5)).epsilon(1e-6));
}

TEST_CASE("a singularity is reported, not stepped over") {
    // y' = y^2, y(0) = 1 is 1/(1 - t), which blows up at t = 1.
    CHECK_THROWS_AS(dormand_prince([](double, const Vector& y) { return Vector{y[0] * y[0]}; }, 0, Vector{1}, 2),
                    std::runtime_error);
}
