#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/numerics/quadrature.hpp"
#include <cmath>
#include <limits>

using namespace cppmath::numerics;

namespace {
const double pi = std::acos(-1.0);
const double inf = std::numeric_limits<double>::infinity();
} // namespace

TEST_CASE("trapezoid and Simpson: exactness and order") {
    // The trapezoid rule is exact for lines, Simpson for cubics.
    CHECK(trapezoid([](double x) { return 3 * x + 1; }, 0, 2, 1) == doctest::Approx(8));
    CHECK(simpson([](double x) { return x * x * x - x; }, -1, 3, 2) == doctest::Approx(16));
    // Halving h divides the error by 4 (trapezoid) and by 16 (Simpson).
    auto f = [](double x) { return std::exp(x); };
    const double exact = std::exp(1.0) - 1;
    const double t1 = std::abs(trapezoid(f, 0, 1, 16) - exact), t2 = std::abs(trapezoid(f, 0, 1, 32) - exact);
    const double s1 = std::abs(simpson(f, 0, 1, 16) - exact), s2 = std::abs(simpson(f, 0, 1, 32) - exact);
    CHECK(t1 / t2 == doctest::Approx(4).epsilon(0.01));
    CHECK(s1 / s2 == doctest::Approx(16).epsilon(0.01));
    // For a periodic integrand over a whole period the trapezoid rule converges exponentially.
    CHECK(trapezoid([](double x) { return std::exp(std::cos(x)); }, 0, 2 * pi, 16) ==
          doctest::Approx(2 * pi * 1.2660658777520083).epsilon(1e-14));   // 2π I₀(1)
    CHECK_THROWS_AS(simpson(f, 0, 1, 3), std::invalid_argument);
    CHECK_THROWS_AS(trapezoid(f, 0, 1, 0), std::invalid_argument);
    CHECK_THROWS_AS(trapezoid(f, 0, inf, 4), std::invalid_argument);
}

TEST_CASE("Gauss–Legendre: nodes, weights, and exactness to degree 2n - 1") {
    const QuadratureRule two = gauss_legendre_rule(2);
    CHECK(two.nodes[0] == doctest::Approx(-1 / std::sqrt(3.0)));
    CHECK(two.nodes[1] == doctest::Approx(1 / std::sqrt(3.0)));
    CHECK(two.weights[0] == doctest::Approx(1));
    for (std::size_t n : {1u, 3u, 5u, 20u, 101u}) {
        const QuadratureRule r = gauss_legendre_rule(n);
        double total = 0;
        for (std::size_t i = 0; i < n; ++i) {
            total += r.weights[i];
            if (i) CHECK(r.nodes[i - 1] < r.nodes[i]);
        }
        CHECK(total == doctest::Approx(2).epsilon(1e-13));
        // x^k integrates exactly for k <= 2n - 1: ∫_{-1}^{1} x^k = 2/(k+1) for even k, 0 for odd.
        for (unsigned k : {0u, static_cast<unsigned>(2 * n - 2), static_cast<unsigned>(2 * n - 1)}) {
            if (k > 60) continue;
            const double exact = k % 2 ? 0.0 : 2.0 / (k + 1);
            CHECK(gauss_legendre([k](double x) { return std::pow(x, k); }, -1, 1, n) == doctest::Approx(exact).epsilon(1e-12));
        }
    }
    CHECK(gauss_legendre([](double x) { return std::sin(x); }, 0, pi, 10) == doctest::Approx(2).epsilon(1e-14));
    CHECK_THROWS_AS(gauss_legendre_rule(0), std::invalid_argument);
}

TEST_CASE("adaptive Simpson") {
    const QuadratureResult r = adaptive_simpson([](double x) { return std::sqrt(x); }, 0, 1, 1e-10);
    CHECK(r.value == doctest::Approx(2.0 / 3).epsilon(1e-9));
    CHECK(r.evaluations > 0);
    // A sharp peak: adaptivity puts the points where they are needed.
    const QuadratureResult peak = adaptive_simpson([](double x) { return 1 / (1e-4 + x * x); }, -1, 1, 1e-8);
    CHECK(peak.value == doctest::Approx(2 * std::atan(100.0) / 1e-2).epsilon(1e-7));
    CHECK_THROWS_AS(adaptive_simpson([](double x) { return 1 / x; }, 0, 1), std::invalid_argument);   // f(0) = inf
}

TEST_CASE("Gauss–Kronrod: smooth, singular at an end, oscillatory, reversed") {
    QuadratureResult r = gauss_kronrod([](double x) { return std::exp(-x * x); }, -3, 3);
    CHECK(r.value == doctest::Approx(std::sqrt(pi) * std::erf(3.0)).epsilon(1e-12));
    CHECK(r.error < 1e-10);
    // Integrable singularities at the ends: no node lies on them.
    CHECK(gauss_kronrod([](double x) { return 1 / std::sqrt(x); }, 0, 1, 1e-9).value == doctest::Approx(2).epsilon(1e-8));
    CHECK(gauss_kronrod([](double x) { return std::log(x); }, 0, 1, 1e-9).value == doctest::Approx(-1).epsilon(1e-8));
    CHECK(gauss_kronrod([](double x) { return std::sin(50 * x); }, 0, pi / 2).value ==
          doctest::Approx((1 - std::cos(25 * pi)) / 50).epsilon(1e-10));
    CHECK(gauss_kronrod([](double x) { return x; }, 1, 0).value == doctest::Approx(-0.5));
    CHECK(gauss_kronrod([](double x) { return x; }, 2, 2).value == 0);
    // A polynomial of degree <= 22 is integrated exactly by one K15 panel... and the estimate says so.
    r = gauss_kronrod([](double x) { return std::pow(x, 8); }, 0, 1);
    CHECK(r.value == doctest::Approx(1.0 / 9));
    CHECK(r.evaluations == 60);   // the 4 initial panels, no splitting
}

TEST_CASE("integrate: infinite bounds") {
    CHECK(integrate([](double x) { return std::exp(-x * x); }, -inf, inf).value == doctest::Approx(std::sqrt(pi)).epsilon(1e-10));
    CHECK(integrate([](double x) { return 1 / (1 + x * x); }, 0, inf).value == doctest::Approx(pi / 2).epsilon(1e-10));
    CHECK(integrate([](double x) { return std::exp(x); }, -inf, 0).value == doctest::Approx(1).epsilon(1e-10));
    CHECK(integrate([](double x) { return std::exp(-x); }, inf, 0).value == doctest::Approx(-1).epsilon(1e-10));   // reversed
    CHECK_THROWS_AS(integrate([](double x) { return 1 / x; }, 1, inf), std::invalid_argument);                    // diverges
}

TEST_CASE("integrate2d: iterated integrals over rectangles") {
    // ∫₀¹∫₀² x y² dy dx = (1/2)(8/3) = 4/3
    CHECK(integrate2d([](double x, double y) { return x * y * y; }, 0, 1, 0, 2).value == doctest::Approx(4.0 / 3).epsilon(1e-10));
    // The Gaussian over the plane: π.
    const QuadratureResult g = integrate2d([](double x, double y) { return std::exp(-x * x - y * y); }, -inf, inf, -inf, inf);
    CHECK(g.value == doctest::Approx(pi).epsilon(1e-8));
    CHECK(g.evaluations > 0);
}
