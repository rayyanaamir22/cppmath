#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <cmath>
#include <random>
#include "cppmath/linalg/banded.hpp"
#include "cppmath/numerics/stencil.hpp"

using namespace cppmath;

TEST_CASE("second difference: SIMD and scalar paths agree, on every length") {
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> d(-5, 5);
    for (std::size_t n = 0; n < 40; ++n) {
        std::vector<double> u(n);
        for (auto& v : u) v = d(rng);
        std::vector<double> a(n, 7.0), b(n, 7.0);
        numerics::second_difference(u, a, 0.1, false);
        numerics::second_difference(u, b, 0.1, true);
        for (std::size_t i = 0; i < n; ++i) CHECK(a[i] == doctest::Approx(b[i]).epsilon(1e-12));
        if (n >= 3) {
            CHECK(a[0] == 7.0);   // the ends are left to the boundary conditions
            CHECK(a[n - 1] == 7.0);
        }
    }
}

TEST_CASE("second difference is exact for quadratics and second order in h") {
    const auto error = [](std::size_t n) {
        const double h = 1.0 / (n - 1);
        std::vector<double> u(n), out(n);
        for (std::size_t i = 0; i < n; ++i) u[i] = std::sin(3 * i * h);
        numerics::second_difference(u, out, h);
        double worst = 0;
        for (std::size_t i = 1; i + 1 < n; ++i) worst = std::max(worst, std::fabs(out[i] + 9 * std::sin(3 * i * h)));
        return worst;
    };
    CHECK(std::log2(error(51) / error(101)) == doctest::Approx(2).epsilon(0.05));
    std::vector<double> u = {0, 1, 4, 9, 16}, out(5);   // x^2 with h = 1: exactly 2
    numerics::second_difference(u, out, 1.0);
    for (std::size_t i = 1; i < 4; ++i) CHECK(out[i] == 2.0);
    CHECK_THROWS_AS(numerics::second_difference(u, out, 0.0), std::invalid_argument);
    std::vector<double> small(3);
    CHECK_THROWS_AS(numerics::second_difference(u, small, 1.0), std::invalid_argument);
}

TEST_CASE("first differences") {
    std::vector<double> u = {0, 1, 4, 9, 16}, out(5);
    numerics::first_difference(u, out, 1.0, numerics::Difference::Central);
    CHECK(out[2] == 4.0);   // exact for quadratics
    numerics::first_difference(u, out, 1.0, numerics::Difference::Backward);
    CHECK(out[2] == 3.0);
    numerics::first_difference(u, out, 1.0, numerics::Difference::Forward);
    CHECK(out[2] == 5.0);
}

TEST_CASE("the Thomas algorithm agrees with dense elimination") {
    std::mt19937 rng(5);
    std::uniform_real_distribution<double> d(-1, 1);
    for (std::size_t n : {1u, 2u, 5u, 30u}) {
        std::vector<double> lo(n), di(n), up(n), x(n), rhs(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            lo[i] = d(rng);
            up[i] = d(rng);
            di[i] = 3 + d(rng);   // diagonally dominant
            x[i] = d(rng);
        }
        for (std::size_t i = 0; i < n; ++i) {
            rhs[i] = di[i] * x[i];
            if (i > 0) rhs[i] += lo[i] * x[i - 1];
            if (i + 1 < n) rhs[i] += up[i] * x[i + 1];
        }
        const auto got = linalg::solve_tridiagonal(lo, di, up, rhs);
        for (std::size_t i = 0; i < n; ++i) CHECK(got[i] == doctest::Approx(x[i]).epsilon(1e-12));
    }
    CHECK_THROWS_AS(linalg::solve_tridiagonal({0, 1}, {0, 1}, {1, 0}, {1, 1}), std::domain_error);
    CHECK_THROWS_AS(linalg::solve_tridiagonal({0}, {1, 1}, {0}, {1}), std::invalid_argument);
}
