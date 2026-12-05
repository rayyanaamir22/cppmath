#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <cmath>
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/diffeq/pde_solve.hpp"

using namespace cppmath;
using diffeq::PdeForm;
using diffeq::PdeType;
using M = diffeq::PdeSolveOptions::Method;

namespace {
const char* const heat = "u_t = u_xx; u(x, 0) = sin(pi*x); u(0, t) = 0; u(1, t) = 0";
double heat_exact(double x, double t) { return std::exp(-M_PI * M_PI * t) * std::sin(M_PI * x); }

diffeq::PdeSolution with(const std::string& text, M method, std::size_t points = 101) {
    diffeq::PdeSolveOptions o;
    o.method = method;
    o.points = points;
    return diffeq::solve_pde(text, o);
}

double worst_error(const diffeq::PdeSolution& s, double (*exact)(double, double), double t) {
    double worst = 0;
    for (double x = 0.05; x < 1; x += 0.1) worst = std::max(worst, std::fabs(s.evaluate({{"x", x}, {"t", t}}) - exact(x, t)));
    return worst;
}
}

TEST_CASE("reading PDEs: notations, conditions, domains") {
    const auto a = diffeq::parse_pde("u_t = 2*u_xx");
    const auto b = diffeq::parse_pde("diff(u, t) = 2*diff(u, x, x)");
    const auto c = diffeq::parse_pde("\\frac{\\partial u}{\\partial t} = 2\\frac{\\partial^{2} u}{\\partial x^{2}}");
    CHECK(a.pde.lhs->equals(*b.pde.lhs));
    CHECK(a.pde.rhs->equals(*c.pde.rhs));
    CHECK(a.pde.independents == std::vector<std::string>{"x", "t"});   // space first, then time
    CHECK(a.pde.toString() == "u_t = 2 * u_xx");
    CHECK(a.pde.toLatex() == "\\frac{\\partial u}{\\partial t} = 2\\frac{\\partial^{2} u}{\\partial x^{2}}");
    // mixed partials in canonical order
    CHECK(diffeq::parse_pde("diff(u, t, x) = u").pde.toString() == "u_xt = u");
    CHECK_THROWS_AS(diffeq::parse_pde("diff(u, t, x) = diff(u, x, t)"), std::invalid_argument);   // cancels: 0 = 0

    const auto p = diffeq::parse_pde(heat);
    REQUIRE(p.conditions.size() == 3);
    CHECK(p.domain.at("x").lo == 0);
    CHECK(p.domain.at("x").hi == 1);
    CHECK(p.domain.at("t").lo == 0);
    CHECK(std::isinf(p.domain.at("t").hi));
    CHECK(p.find("t", 0) != nullptr);
    CHECK(p.find("x", 1) != nullptr);
    const auto q = diffeq::parse_pde("u_t = u_xx; x in [0, 2]; u_x(0, t) = 0; periodic in y");
    CHECK(q.domain.at("x").hi == 2);
    CHECK(q.conditions[0].derivative == std::vector<std::string>{"x"});
    CHECK(q.periodic == std::vector<std::string>{"y"});
    CHECK(diffeq::parse_pde("w_t = w_xx").pde.dependent == "w");

    CHECK_THROWS_AS(diffeq::parse_pde("u = x + t"), std::invalid_argument);           // no derivative
    CHECK_THROWS_AS(diffeq::parse_pde("u_t = u_xx; u_t = u"), std::invalid_argument);  // two equations
}

TEST_CASE("classification") {
    auto kind = [](const char* text) { return diffeq::parse_pde(text).pde.classify(); };
    CHECK(kind("u_t = u_xx").type == PdeType::Parabolic);
    CHECK(kind("u_tt = 4*u_xx").type == PdeType::Hyperbolic);
    CHECK(kind("u_xx + u_yy = 0").type == PdeType::Elliptic);
    CHECK(kind("u_xx + 2*u_xy + u_yy = 0").type == PdeType::Parabolic);
    const auto tricomi = kind("y*u_xx + u_yy = 0");
    CHECK(tricomi.type == PdeType::Mixed);
    CHECK(tricomi.description == "mixed type: hyperbolic where y < 0, parabolic where y = 0, elliptic where y > 0");
    CHECK(kind("u_t + 3*u_x = 0").type == PdeType::Transport);
    CHECK(kind("u_t + u*u_x = 0").type == PdeType::Quasilinear);
    CHECK_FALSE(kind("u_t + u*u_x = 0").linear);
    CHECK(kind("u_t = u_xxx").type == PdeType::Other);
}

TEST_CASE("separation of variables") {
    auto s = diffeq::solve_pde("u_t = 2*u_xx; u(x, 0) = sin(pi*x); u(0, t) = 0; u(1, t) = 0");
    CHECK(s.form == PdeForm::Exact);
    CHECK(s.toString() == "u = exp(-(2 * pi ^ 2 * t)) * sin(pi * x)");
    CHECK(s.verified);

    s = diffeq::solve_pde("u_t = u_xx; u(x, 0) = x*(1 - x); u(0, t) = 0; u(1, t) = 0");
    CHECK(s.form == PdeForm::Series);
    REQUIRE(s.series.size() == 1);
    REQUIRE(s.series[0].coefficient);   // closed form: 4 (1 - (-1)^n) / (n pi)^3, so 8 / (n pi)^3 for odd n
    for (int n = 1; n <= 6; ++n) {
        const double want = n % 2 ? 8 / std::pow(n * M_PI, 3) : 0;
        CHECK(core::evaluate_real(*s.series[0].coefficient, [&] { core::Environment<double> e; e.bind("n", n); return e; }()) ==
              doctest::Approx(want).epsilon(1e-12).scale(1));
    }
    CHECK(s.verified);
    CHECK(s.evaluate({{"x", 0.5}, {"t", 0}}) == doctest::Approx(0.25).epsilon(1e-6));

    s = diffeq::solve_pde("u_tt = 4*u_xx; u(x, 0) = sin(pi*x); u_t(x, 0) = 0; u(0, t) = 0; u(1, t) = 0");
    CHECK(s.toString() == "u = cos(2 * pi * t) * sin(pi * x)");
    s = diffeq::solve_pde("u_t = u_xx; u(x, 0) = 1 + cos(pi*x); u_x(0, t) = 0; u_x(1, t) = 0");   // insulated ends
    CHECK(s.toString() == "u = 1 + exp(-(pi ^ 2 * t)) * cos(pi * x)");
    s = diffeq::solve_pde("u_xx + u_yy = 0; u(x, 0) = 0; u(x, 1) = sin(pi*x); u(0, y) = 0; u(1, y) = 0");
    CHECK(s.toString() == "u = sinh(pi * y) / sinh(pi) * sin(pi * x)");
    CHECK(s.verified);

    s = diffeq::solve_pde("u_t = u_xx; u(x, 0) = exp(x); u(0, t) = 0; u(1, t) = 0");   // coefficients by quadrature
    CHECK(s.form == PdeForm::Series);
    CHECK(s.verified);
    CHECK(s.notes.size() == 2);   // how the coefficients were found, and the slow convergence (data not 0 at the ends)
}

TEST_CASE("characteristics") {
    auto s = diffeq::solve_pde("u_t + 3*u_x = 0; u(x, 0) = exp(-x^2)");
    CHECK(s.toString() == "u = exp(-(x - 3 * t) ^ 2)");
    CHECK(s.verified);
    s = diffeq::solve_pde("u_t + 2*u_x = -u; u(x, 0) = sin(x)");    // decay along the characteristics
    CHECK(s.verified);
    CHECK(s.evaluate({{"x", 1}, {"t", 0.5}}) == doctest::Approx(std::sin(0.0) * std::exp(-0.5)).scale(1));
    s = diffeq::solve_pde("u_t + x*u_x = 0; u(x, 0) = sin(x)");     // curved characteristics, x = C e^t
    CHECK(s.toString() == "u = sin(x / exp(t))");
    CHECK(s.verified);
    s = diffeq::solve_pde("u_t + u*u_x = 0; u(x, 0) = -x; x in [-1, 1]");   // Burgers
    CHECK(s.form == PdeForm::Implicit);
    REQUIRE(s.shock_time);
    CHECK(*s.shock_time == doctest::Approx(1));                      // 1 / max(-f') = 1
    CHECK(s.evaluate({{"x", 0.5}, {"t", 0.5}}) == doctest::Approx(-1.0));   // u = -x / (1 - t)
    CHECK(s.verified);
}

TEST_CASE("Crank-Nicolson: second order, and stable at large steps") {
    auto s = with(heat, M::CrankNicolson, 41);
    CHECK(s.form == PdeForm::Grid);
    const double coarse = worst_error(s, heat_exact, 0.5);
    const double fine = worst_error(with(heat, M::CrankNicolson, 81), heat_exact, 0.5);
    CHECK(std::log2(coarse / fine) == doctest::Approx(2).epsilon(0.1));
    diffeq::PdeSolveOptions big;
    big.method = M::CrankNicolson;
    big.time_step = 0.05;   // 2000 times the explicit stability limit h^2/2 at h = 0.01
    const auto stable = diffeq::solve_pde(heat, big);
    CHECK(worst_error(stable, heat_exact, 1) < 1e-3);
    // Neumann ends: the mean is conserved.
    const auto n = with("u_t = u_xx; u(x, 0) = 1 + cos(pi*x); u_x(0, t) = 0; u_x(1, t) = 0; t in [0, 2]", M::CrankNicolson);
    CHECK(n.evaluate({{"x", 0.3}, {"t", 2}}) == doctest::Approx(1).epsilon(1e-4));
}

TEST_CASE("the method of lines") {
    // Heat by RK45: same answer as the exact one (second order in space).
    auto s = with(heat, M::Lines, 41);
    const double coarse = worst_error(s, heat_exact, 0.5);
    const double fine = worst_error(with(heat, M::Lines, 81), heat_exact, 0.5);
    CHECK(std::log2(coarse / fine) == doctest::Approx(2).epsilon(0.1));
    // Wave: energy is (nearly) conserved; the exact solution comes back after a period.
    const auto w = with("u_tt = u_xx; u(x, 0) = sin(pi*x); u_t(x, 0) = 0; u(0, t) = 0; u(1, t) = 0; t in [0, 2]", M::Lines);
    CHECK(w.evaluate({{"x", 0.5}, {"t", 2}}) == doctest::Approx(1).epsilon(1e-3));
    CHECK(w.evaluate({{"x", 0.5}, {"t", 1}}) == doctest::Approx(-1).epsilon(1e-3));
    // A nonlinear equation (no exact method): Fisher-KPP stays between 0 and 1.
    // (Nonlinear terms go through the expression interpreter at every node, so a coarse grid keeps this quick.)
    const auto f = with("u_t = u_xx + u*(1 - u); u(x, 0) = 0.5*(1 + cos(pi*x)); u_x(0, t) = 0; u_x(1, t) = 0; t in [0, 0.5]", M::Auto, 21);
    CHECK(f.form == PdeForm::Grid);
    for (double x = 0; x <= 1; x += 0.25) {
        const double v = f.evaluate({{"x", x}, {"t", 0.5}});
        CHECK(v > 0);
        CHECK(v <= 1 + 1e-9);
    }
    // Periodic advection-diffusion: the mean is conserved.
    const auto p = with("u_t = 0.1*u_xx - u_x; u(x, 0) = 1 + sin(2*pi*x); x in [0, 1]; periodic in x", M::Auto);
    double mean = 0;
    for (int i = 0; i < 100; ++i) mean += p.evaluate({{"x", i / 100.0}, {"t", 1}}) / 100;
    CHECK(mean == doctest::Approx(1).epsilon(1e-6));
}

TEST_CASE("Poisson's equation by red-black SOR") {
    // u = x^2 - y^2 is harmonic; u = sin(pi x) sin(pi y) solves u_xx + u_yy = -2 pi^2 u.
    const char* laplace = "u_xx + u_yy = 0; u(0, y) = -y^2; u(1, y) = 1 - y^2; u(x, 0) = x^2; u(x, 1) = x^2 - 1";
    auto s = with(laplace, M::Auto, 21);   // two nonzero sides: not separated here, so solved numerically
    CHECK(s.form == PdeForm::Grid);
    CHECK(s.evaluate({{"x", 0.4}, {"y", 0.6}}) == doctest::Approx(0.16 - 0.36).epsilon(1e-9).scale(1));   // exact for quadratics
    const auto e = [](std::size_t n) {
        const auto s = with("u_xx + u_yy = -2*pi^2*sin(pi*x)*sin(pi*y); u(0, y) = 0; u(1, y) = 0; u(x, 0) = 0; u(x, 1) = 0", M::Auto, n);
        return std::fabs(s.evaluate({{"x", 0.5}, {"y", 0.5}}) - 1);
    };
    CHECK(std::log2(e(21) / e(41)) == doctest::Approx(2).epsilon(0.1));
}

TEST_CASE("errors") {
    CHECK_THROWS_AS(diffeq::solve_pde("u_t = u_xx; u(x, 0) = sin(x)"), std::invalid_argument);       // x unbounded
    CHECK_THROWS_AS(diffeq::solve_pde("y*u_xx + u_yy = 0"), std::invalid_argument);                    // mixed type
    CHECK_THROWS_AS(with("u_t = u_xx + u^2; u(x, 0) = sin(pi*x); u(0, t) = 0; u(1, t) = 0", M::Exact), std::invalid_argument);
}
