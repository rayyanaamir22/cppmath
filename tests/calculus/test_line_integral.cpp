#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/calculus/line_integral.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include <cmath>
#include <functional>
#include <stdexcept>

using namespace cppmath;
using namespace cppmath::calculus;

namespace {
core::ExprPtr P(const std::string& s) { return core::parse::Parser().parse(s); }
ExpressionVector field(std::initializer_list<const char*> parts) {
    ExpressionVector out;
    for (const char* p : parts) out.push_back(P(p));
    return out;
}
Curve curve(std::initializer_list<const char*> parts, const char* from, const char* to) {
    return Curve{field(parts), "t", P(from), P(to)};
}
const double pi = std::acos(-1.0);
std::vector<std::string> titles(const core::StepLog& log) {
    std::vector<std::string> out;
    std::function<void(const std::vector<core::Step>&)> walk = [&](const std::vector<core::Step>& level) {
        for (const auto& s : level) {
            out.push_back(s.title);
            walk(s.substeps);
        }
    };
    walk(log.steps());
    return out;
}
} // namespace

TEST_CASE("potentials of conservative fields") {
    auto f = potential(field({"2*x*y", "x^2 + 3*y^2"}), {"x", "y"});   // f = x²y + y³
    REQUIRE(f);
    core::Environment<double> env;
    env.bind("x", 1.5);
    env.bind("y", -0.5);
    CHECK(core::evaluate_real(**f, env) == doctest::Approx(1.5 * 1.5 * -0.5 + std::pow(-0.5, 3)));
    CHECK(potential(field({"y*z", "x*z", "x*y"}), {"x", "y", "z"}));   // xyz
    CHECK(potential(field({"cos(x)*exp(y)", "sin(x)*exp(y)"}), {"x", "y"}));
    CHECK_FALSE(potential(field({"-y", "x"}), {"x", "y"}));          // a rotation: curl 2, not conservative
    CHECK_FALSE(potential(field({"y", "x", "x"}), {"x", "y", "z"}));
    CHECK_THROWS_AS(potential(field({"x"}), {"x", "y"}), std::invalid_argument);
}

TEST_CASE("the gradient theorem: the integral of a gradient depends only on the ends") {
    const auto F = field({"2*x*y", "x^2 + 3*y^2"});                    // ∇(x²y + y³)
    // three paths from (0, 0) to (1, 2): f(1, 2) - f(0, 0) = 2 + 8 = 10
    for (const Curve* c : {new Curve(curve({"t", "2*t"}, "0", "1")), new Curve(curve({"t^2", "2*t^3"}, "0", "1")),
                           new Curve(curve({"sin(pi*t/2)", "2*t"}, "0", "1"))}) {
        const IntegralResult r = line_integral(F, {"x", "y"}, *c);
        CHECK(r.exact);
        CHECK(core::pretty(*r.value) == "10");
        CHECK(r.method.find("gradient theorem") != std::string::npos);
        delete c;
    }
    // a closed curve: zero circulation
    CHECK(line_integral(F, {"x", "y"}, curve({"cos(t)", "sin(t)"}, "0", "2*pi")).numeric == doctest::Approx(0).epsilon(1e-12));
    core::StepLog log;
    line_integral(F, {"x", "y"}, curve({"t", "2*t"}, "0", "1"), &log);
    CHECK(titles(log) == std::vector<std::string>{"Find a potential", "Use the gradient theorem"});
}

TEST_CASE("fields without a potential: the parametrised integral") {
    // the rotation F = (-y, x) around the unit circle: ∮ = 2π (twice the area, by Green's theorem)
    const IntegralResult r = line_integral(field({"-y", "x"}), {"x", "y"}, curve({"cos(t)", "sin(t)"}, "0", "2*pi"));
    CHECK(r.numeric == doctest::Approx(2 * pi));
    CHECK(r.method.find("parametrised") != std::string::npos);
    // the vortex (-y, x)/(x² + y²) is curl-free away from 0 but circles it: 2π, not the 0 a potential would give
    const IntegralResult v = line_integral(field({"-y/(x^2 + y^2)", "x/(x^2 + y^2)"}), {"x", "y"}, curve({"cos(t)", "sin(t)"}, "0", "2*pi"));
    CHECK(v.numeric == doctest::Approx(2 * pi));
    CHECK_THROWS_AS(line_integral(field({"x", "y"}), {"x", "y"}, curve({"t"}, "0", "1")), std::invalid_argument);
    CHECK_THROWS_AS(line_integral(field({"x", "y"}), {"x", "y"}, Curve{field({"t", "s"}), "t", P("0"), P("1")}), std::invalid_argument);
}

TEST_CASE("scalar line integrals: arc length and mass") {
    CHECK(scalar_line_integral(*P("1"), {"x", "y"}, curve({"cos(t)", "sin(t)"}, "0", "2*pi")).numeric == doctest::Approx(2 * pi));
    CHECK(scalar_line_integral(*P("1"), {"x", "y"}, curve({"3*t", "4*t"}, "0", "1")).numeric == doctest::Approx(5));
    // ∫ x ds along the parabola y = x² from 0 to 1: (5√5 − 1)/12
    CHECK(scalar_line_integral(*P("x"), {"x", "y"}, curve({"t", "t^2"}, "0", "1")).numeric ==
          doctest::Approx((5 * std::sqrt(5.0) - 1) / 12));
}

TEST_CASE("Green's theorem on a rectangle agrees with the boundary integral") {
    // P = x y², Q = x² + y on [0, 2] x [0, 1]: ∬ (2x - 2xy) dA = 4 - 2 = 2
    const IntegralResult g = green_rectangle(*P("x*y^2"), *P("x^2 + y"), "x", *P("0"), *P("2"), "y", *P("0"), *P("1"));
    CHECK(g.exact);
    CHECK(g.numeric == doctest::Approx(2));
    // the four sides, counterclockwise
    const auto F = field({"x*y^2", "x^2 + y"});
    double boundary = 0;
    boundary += line_integral(F, {"x", "y"}, curve({"2*t", "0"}, "0", "1")).numeric;     // bottom, left to right
    boundary += line_integral(F, {"x", "y"}, curve({"2", "t"}, "0", "1")).numeric;       // right, upwards
    boundary += line_integral(F, {"x", "y"}, curve({"2 - 2*t", "1"}, "0", "1")).numeric; // top, right to left
    boundary += line_integral(F, {"x", "y"}, curve({"0", "1 - t"}, "0", "1")).numeric;   // left, downwards
    CHECK(boundary == doctest::Approx(g.numeric));
}
