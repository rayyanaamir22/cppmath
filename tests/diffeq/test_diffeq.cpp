#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <cmath>
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include "cppmath/diffeq/existence.hpp"
#include "cppmath/diffeq/solve.hpp"

using namespace cppmath;
using diffeq::Form;

namespace {
diffeq::OdeSolution S(const std::string& text) { return diffeq::solve_ode(text); }

double at(const diffeq::OdeSolution& s, double x, std::size_t branch = 0) {
    core::Environment<double> env;
    env.bind(s.independent, x);
    return core::evaluate_real(*s.branches.at(branch), env);
}
}

TEST_CASE("reading: three notations for the same equation") {
    const auto a = diffeq::parse_problem("y'' + y = 0");
    const auto b = diffeq::parse_problem("diff(y, x, x) + y = 0");
    const auto c = diffeq::parse_problem("\\frac{d^{2}y}{dx^{2}} + y = 0");
    CHECK(a.ode.lhs->equals(*b.ode.lhs));
    CHECK(a.ode.lhs->equals(*c.ode.lhs));
    CHECK(a.ode.order == 2);
    CHECK(a.ode.linear);
    CHECK(a.ode.dependent == "y");
    CHECK(a.ode.independent == "x");
    CHECK(a.ode.toString() == "y'' + y = 0");
    CHECK(a.ode.toLatex() == "\\frac{d^{2}y}{dx^{2}} + y = 0");
}

TEST_CASE("reading: variables, conditions and function notation") {
    auto p = diffeq::parse_problem("x'(t) = -k*x(t); x(0) = 5");
    CHECK(p.ode.dependent == "x");
    CHECK(p.ode.independent == "t");
    REQUIRE(p.conditions.size() == 1);
    CHECK(p.conditions[0].derivative == 0);
    CHECK(p.conditions[0].value->toString() == "5");
    CHECK(p.is_initial_value_problem());

    p = diffeq::parse_problem("y'' = -y; y(0) = 1; y'(0) = 0");
    CHECK(p.conditions.size() == 2);
    CHECK(p.conditions[1].derivative == 1);
    CHECK(p.is_initial_value_problem());
    CHECK(diffeq::parse_problem("\\frac{dy}{dt} = t y \\\\ y(0) = 1").ode.independent == "t");
    CHECK_FALSE(diffeq::parse_problem("y'' = -y; y(0) = 1; y(1) = 0").is_initial_value_problem());   // a boundary value problem
    CHECK_FALSE(diffeq::parse_problem("y' = y^2").ode.linear);

    CHECK_THROWS_AS(diffeq::parse_problem("y = x^2"), std::invalid_argument);                 // no derivative
    CHECK_THROWS_AS(diffeq::parse_problem("y' = y; z(0) = 1"), std::invalid_argument);       // condition on another name
    CHECK_THROWS_AS(diffeq::parse_problem("y' = y; y' = 2y"), std::invalid_argument);        // two equations
    CHECK_THROWS_AS(diffeq::parse_problem("\\frac{\\partial u}{\\partial t} = \\frac{\\partial^{2} u}{\\partial x^{2}}"),
                    std::invalid_argument);   // a PDE: the representation reads it, this solver doesn't take it
}

TEST_CASE("order reduction gives the first-order system") {
    const auto p = diffeq::parse_problem("y'' + 3y' + 2y = x");
    CHECK(core::pretty(*p.ode.highest_derivative()) == "-(3 * y' + 2 * y - x)");
    const auto F = p.ode.system();
    const auto d = F(1.0, linalg::Vector{2, 5});   // y = 2, y' = 5 at x = 1
    CHECK(d[0] == 5);
    CHECK(d[1] == doctest::Approx(1 - 15 - 4));
    CHECK_THROWS_AS(diffeq::parse_problem("y'^2 = y").ode.highest_derivative(), std::invalid_argument);
}

TEST_CASE("first order: linear, separable and exact") {
    auto s = S("y' = -2y");
    CHECK(s.toString() == "y = C₁ * exp(-(2 * x))");
    CHECK(s.method == "exact: linear first order, integrating factor");
    CHECK(s.verified);
    CHECK(s.constants == std::vector<std::string>{"C₁"});

    CHECK(S("y' = x*y").toString() == "y = C₁ * exp(x ^ 2 / 2)");
    CHECK(S("y' + y = x").toString() == "y = C₁ * exp(-x) + (x - 1)");
    CHECK(S("x*y' + y = x^2").verified);            // coefficients that depend on x

    s = S("y' = y^2");
    CHECK(s.method == "exact: separable");
    CHECK(s.toString() == "y = -(1 / (x + C₁))");
    REQUIRE(s.notes.size() == 1);                   // y = 0 is a solution the method divides away
    CHECK(S("y' = 1 + y^2").toString() == "y = tan(x + C₁)");
    CHECK(S("y' + 2*y = x").toString() == "y = C₁ * exp(-(2 * x)) + (x / 2 - 1 / 4)");   // the exponentials cancel
    CHECK(S("y' + y*tan(x) = cos(x)").verified);    // the integrating factor is 1 / cos(x)
    CHECK(S("y' = x/y").branches.size() == 2);      // ± square roots

    s = S("2*x*y + (x^2 + 3*y^2)*y' = 0");
    CHECK(s.method == "exact: exact equation, potential function");
    CHECK(s.form == Form::Implicit);
    CHECK(s.toString() == "x ^ 2 * y + y ^ 3 = C₁");
    CHECK(s.verified);
}

TEST_CASE("linear with constant coefficients") {
    CHECK(S("y'' + y = 0").toString() == "y = C₁ * cos(x) + C₂ * sin(x)");
    CHECK(S("y'' - 2y' + y = 0").toString() == "y = C₁ * exp(x) + C₂ * (x * exp(x))");   // repeated root
    CHECK(S("y'' - 3y' + 2y = 0").toString() == "y = C₁ * exp(2 * x) + C₂ * exp(x)");
    auto s = S("y'' + y = sin(x)");                                                       // resonance
    CHECK(s.method == "exact: linear, constant coefficients; undetermined coefficients (with resonance)");
    CHECK(s.verified);
    for (const char* e : {"y''' - y = 0", "y'' - 2y = 0", "y'' + 4y = x^2 + exp(x)", "y'' + 2y' + 5y = exp(-x)*cos(2*x)",
                          "y'' + y' = 3", "y'''' + 2y'' + y = cos(x)", "y'' - y = x*exp(x)"}) {
        INFO(e);
        s = S(e);
        CHECK(s.form == Form::Explicit);
        CHECK(s.verified);
    }
}

TEST_CASE("conditions fix the constants") {
    auto s = S("y' = -2y; y(0) = 1");
    CHECK(s.toString() == "y = exp(-(2 * x))");
    CHECK(s.constants.empty());
    CHECK(S("y'' + y = 0; y(0) = 1; y'(0) = 0").toString() == "y = cos(x)");
    s = S("y'' - 3y' + 2y = 0; y(0) = 0; y'(0) = 1");
    CHECK(at(s, 1) == doctest::Approx(std::exp(2.0) - std::exp(1.0)));
    s = S("y'' + y = 0; y(0) = 0; y(1) = 1");                       // two points: a boundary value problem, linear
    CHECK(at(s, 1) == doctest::Approx(1));
    CHECK(at(s, 0.5) == doctest::Approx(std::sin(0.5) / std::sin(1.0)));
    CHECK(S("y' = y^2; y(0) = 1").toString() == "y = -(1 / (x - 1))");   // a nonlinear constant
    s = S("y' = x/y; y(0) = 2");                                    // picks the branch through (0, 2)
    REQUIRE(s.branches.size() == 1);
    CHECK(at(s, 0) == doctest::Approx(2));
    CHECK(S("2*x*y + (x^2 + 3*y^2)*y' = 0; y(1) = 1").toString() == "x ^ 2 * y + y ^ 3 = 2");
    CHECK_THROWS_AS(S("y'' + y = 0; y(0) = 0; y(pi) = 1"), std::invalid_argument);   // no solution meets these
}

TEST_CASE("numerically, when no exact method applies") {
    auto s = S("y'' = -sin(y); y(0) = 1; y'(0) = 0");   // the pendulum
    CHECK(s.form == Form::Numeric);
    REQUIRE(s.trajectory);
    // Energy y'^2/2 - cos(y) is conserved.
    const double e0 = -std::cos(1.0);
    for (std::size_t i = 0; i < s.trajectory->states.size(); i += 7) {
        const auto& Y = s.trajectory->states[i];
        CHECK(Y[1] * Y[1] / 2 - std::cos(Y[0]) == doctest::Approx(e0).epsilon(1e-6));
    }
    CHECK_THROWS_AS(S("y'' = -sin(y)"), std::invalid_argument);   // no conditions: nothing to integrate from

    // The numerical answer agrees with the exact one where both exist.
    diffeq::OdeOptions numeric_only;
    const auto p = diffeq::parse_problem("y'' + y = 0; y(0) = 1; y'(0) = 0");
    diffeq::OdeSolution exact = diffeq::solve_ode(p);
    const auto traj = numerics::dormand_prince(p.ode.system(), 0, linalg::Vector{1, 0}, 10);
    for (double x = 0; x <= 10; x += 0.5) CHECK(traj.at(x)[0] == doctest::Approx(at(exact, x)).epsilon(1e-6));
}

TEST_CASE("LaTeX in and out") {
    const auto s = S("\\frac{dy}{dx} = 3y \\\\ y(0) = 2");
    CHECK(s.toString() == "y = 2 * exp(3 * x)");
    CHECK(s.toLatex() == "y = 2e^{3x}");
}

TEST_CASE("existence and uniqueness: Picard-Lindelöf and Peano") {
    auto report = [](const char* text) { return diffeq::existence_uniqueness(diffeq::parse_problem(text)); };
    auto r = report("y' = y^2; y(0) = 1");                  // smooth: unique near 0 (the solution 1/(1 - x) blows up at 1)
    CHECK(r.verdict == diffeq::Verdict::Unique);
    CHECK(r.h > 0);
    CHECK(r.h <= 1);
    CHECK(r.lipschitz == doctest::Approx(4));                // |∂f/∂y| = 2|y| <= 4 on |y - 1| <= 1
    CHECK_FALSE(r.linear);
    r = report("y' = sqrt(abs(y)); y(0) = 0");               // continuous, not Lipschitz at 0: y = 0 and y = x²/4
    CHECK(r.verdict == diffeq::Verdict::Exists);
    CHECK(r.reason.find("need not be unique") != std::string::npos);
    r = report("y' = 1/(x*y); y(0) = 1");                    // undefined at x = 0
    CHECK(r.verdict == diffeq::Verdict::Unknown);
    r = report("y' = y/x + x; y(1) = 2");                    // linear: unique wherever 1/x and x are continuous
    CHECK(r.verdict == diffeq::Verdict::Unique);
    CHECK(r.linear);
    CHECK(r.from == doctest::Approx(0).epsilon(1e-9));
    CHECK(std::isinf(r.to));
    r = report("y' = -2*y; y(0) = 1");
    CHECK(std::isinf(r.from));
    CHECK(std::isinf(r.to));
    CHECK_THROWS_AS(report("y'' = -y; y(0) = 1; y'(0) = 0"), std::invalid_argument);   // first order only
    CHECK_THROWS_AS(diffeq::existence_uniqueness(diffeq::parse_problem("y' = y")), std::invalid_argument);   // no condition

    // solve_ode says so when the answer may not be the only one
    const auto s = diffeq::solve_ode("y' = sqrt(abs(y)); y(0) = 0");
    bool noted = false;
    for (const auto& n : s.notes) noted = noted || n.find("may not be unique") != std::string::npos;
    CHECK(noted);
}
