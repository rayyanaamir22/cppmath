#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/calculus/integrate.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include <cmath>

using namespace cppmath;

namespace {
core::ExprPtr P(const std::string& s) { return core::parse::Parser().parse(s); }
calculus::IntegralResult I(const char* f, const char* a, const char* b) {
    return calculus::definite_integral(*P(f), "x", *P(a), *P(b));
}
std::string exact(const char* f, const char* a, const char* b) {
    const auto r = I(f, a, b);
    REQUIRE(r.exact);
    return core::pretty(*r.value);
}
const double pi = std::acos(-1.0);
} // namespace

TEST_CASE("exact values, checked by quadrature") {
    CHECK(exact("x^2", "0", "1") == "1 / 3");
    CHECK(exact("sin(x)", "0", "pi") == "2");
    CHECK(exact("x * sin(x)", "0", "pi/2") == "1");
    CHECK(exact("x^2", "1", "0") == "-(1 / 3)");   // reversed bounds
    CHECK(exact("x", "2", "2") == "0");
    const auto r = I("1/(x^2 - 1)", "2", "3");
    CHECK(r.exact);
    CHECK(r.numeric == doctest::Approx(0.5 * std::log(1.5)));
    CHECK(r.method == "antiderivative, checked by quadrature");
}

TEST_CASE("improper integrals: infinite bounds and singular ends") {
    CHECK(exact("x * exp(-x)", "0", "inf") == "1");
    CHECK(exact("1/(1 + x^2)", "-inf", "inf") == "pi");
    CHECK(exact("1/sqrt(x)", "0", "1") == "2");
    CHECK(exact("log(x)", "0", "1") == "-1");
    CHECK(exact("exp(x)", "-inf", "0") == "1");
}

TEST_CASE("no elementary antiderivative: the numerical value") {
    auto r = I("exp(-x^2)", "-inf", "inf");
    CHECK_FALSE(r.exact);
    CHECK(r.numeric == doctest::Approx(std::sqrt(pi)).epsilon(1e-10));
    CHECK(r.method == "numerical (Gauss-Kronrod)");
    r = I("sin(x)/x", "1", "2");
    CHECK_FALSE(r.exact);
    CHECK(r.numeric == doctest::Approx(0.659329906435512).epsilon(1e-10));   // Si(2) - Si(1)
}

TEST_CASE("divergent integrals and hidden singularities") {
    CHECK_THROWS_WITH_AS(I("1/x", "1", "inf"), doctest::Contains("diverges"), std::domain_error);
    CHECK_THROWS_AS(I("1/x^2", "0", "1"), std::domain_error);
    // The antiderivative -1/x would give -2 here: the singularity at 0 is inside the interval. The continuity check
    // finds it, the integral is split there, and the piece from -1 to 0 diverges.
    CHECK_THROWS_WITH_AS(I("1/x^2", "-1", "1"), doctest::Contains("diverges"), std::domain_error);
    CHECK_THROWS_WITH_AS(I("tan(x)", "0", "3"), doctest::Contains("diverges"), std::domain_error);   // a pole at pi/2
    CHECK_THROWS_WITH_AS(I("sqrt(x)", "-1", "1"), doctest::Contains("not defined on"), std::domain_error);
}

TEST_CASE("the fundamental theorem's hypothesis: split where the integrand is not continuous") {
    auto r = I("1/sqrt(abs(x))", "-1", "1");   // integrable singularity at 0: 2 + 2
    CHECK(r.numeric == doctest::Approx(4).epsilon(1e-6));
    CHECK(r.method.find("split") != std::string::npos);
    r = I("abs(x)/x", "-1", "1");              // a jump: -1 + 1
    CHECK(r.numeric == doctest::Approx(0).epsilon(1e-9));
    // a fractional power of a negative number is undefined in this library, so (x - 2)^(1/3) is undefined left of 2
    CHECK_THROWS_WITH_AS(I("(x - 2)^(1/3)", "1", "3"), doctest::Contains("not defined on"), std::domain_error);
    CHECK(I("x^2", "0", "1").method == "antiderivative, checked by quadrature");   // continuous: no split
}

TEST_CASE("double integrals over rectangles") {
    auto D = [](const char* f, const char* ax, const char* bx, const char* ay, const char* by) {
        return calculus::double_integral(*P(f), "x", *P(ax), *P(bx), "y", *P(ay), *P(by));
    };
    auto r = D("x * y^2", "0", "1", "0", "2");
    CHECK(r.exact);
    CHECK(core::pretty(*r.value) == "4 / 3");
    r = D("sin(x + y)", "0", "pi", "0", "pi/2");
    CHECK(r.exact);
    CHECK(r.numeric == doctest::Approx(2));
    r = D("exp(-x^2 - y^2)", "-inf", "inf", "-inf", "inf");   // the Gaussian: pi, found numerically
    CHECK_FALSE(r.exact);
    CHECK(r.numeric == doctest::Approx(pi).epsilon(1e-8));
}

TEST_CASE("bad input") {
    CHECK_THROWS_AS(calculus::definite_integral(*P("exp(y * x^2)"), "x", *P("0"), *P("1")), std::invalid_argument);   // no antiderivative
    CHECK_THROWS_AS(calculus::definite_integral(*P("exp(-y * x)"), "x", *P("0"), *P("inf")), std::invalid_argument);
    CHECK_THROWS_AS(calculus::double_integral(*P("x * z"), "x", *P("0"), *P("1"), "y", *P("0"), *P("1")), std::invalid_argument);
}

TEST_CASE("symbolic bounds and parameters: F(b) - F(a), the fundamental theorem of calculus") {
    auto symbolic = [](const char* f, const char* var, const char* a, const char* b) {
        const auto r = calculus::definite_integral(*P(f), var, *P(a), *P(b));
        CHECK(r.exact);
        return core::pretty(*r.value);
    };
    CHECK(symbolic("sin(t)", "t", "0", "x") == "1 - cos(x)");
    CHECK(symbolic("2*t", "t", "a", "b") == "b ^ 2 - a ^ 2");
    CHECK(symbolic("exp(t)", "t", "x", "2*x") == "exp(2 * x) - exp(x)");
    const auto r = calculus::definite_integral(*P("a*x"), "x", *P("0"), *P("1"));
    CHECK(std::isnan(r.numeric));                       // it depends on a
    CHECK(r.method.find("fundamental theorem of calculus") != std::string::npos);
    const auto closed = calculus::definite_integral(*P("t"), "t", *P("0"), *P("y - y + 1"));
    CHECK(closed.exact);
}
