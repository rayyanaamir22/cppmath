#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <cmath>
#include "cppmath/calculus/diff.hpp"
#include "cppmath/calculus/integrate.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/parse/Parser.hpp"

using namespace cppmath;
using namespace cppmath::core;

namespace {
ExprPtr P(const std::string& s) { return parse::Parser().parse(s); }
std::string I(const std::string& s) { return pretty(*calculus::antiderivative(*P(s), "x")); }

// d/dx of the antiderivative must be the integrand, at every sample point where both are defined.
void check(const std::string& integrand) {
    const ExprPtr f = P(integrand);
    ExprPtr F;
    REQUIRE_NOTHROW(F = calculus::antiderivative(*f, "x"));
    const ExprPtr dF = calculus::differentiate(*F, "x");
    INFO(integrand << "  ->  " << pretty(*F));
    int compared = 0;
    for (double x = -3.7; x < 4; x += 0.29) {
        Environment<double> env;
        env.bind("x", x);
        env.bind("a", 1.5);
        double want, got;
        try {
            want = evaluate_real(*f, env);
            got = evaluate_real(*dF, env);
        } catch (const std::exception&) {
            continue;
        }
        if (!std::isfinite(want) || !std::isfinite(got)) continue;
        CHECK(got == doctest::Approx(want).epsilon(1e-8).scale(1));
        ++compared;
    }
    CHECK(compared >= 5);
}
}

TEST_CASE("linearity and the table") {
    CHECK(I("3") == "3 * x");
    CHECK(I("x") == "x ^ 2 / 2");
    CHECK(I("x^3") == "x ^ 4 / 4");
    CHECK(I("1/x") == "log(abs(x))");
    CHECK(I("exp(x)") == "exp(x)");
    CHECK(I("cos(x)") == "sin(x)");
    CHECK(I("1 / (1 + x^2)") == "atan(x)");
    for (const char* f : {"3", "x", "x^3 - 2*x + 5", "1/x", "3/x", "x^(-2)", "sqrt(x)", "1/sqrt(x)", "exp(x)", "exp(2*x + 1)",
                          "sin(x)", "cos(3*x)", "tan(x)", "log(x)", "2^x", "1/(1 + x^2)", "1/sqrt(1 - x^2)", "1/cos(x)^2",
                          "(2*x + 1)^5", "1/(3*x - 2)", "a * sin(x)", "sin(x) / a", "pi * x^2"})
        check(f);
}

TEST_CASE("rational functions by partial fractions") {
    for (const char* f : {"1 / (x^2 - 1)", "x / (x^2 + 1)", "1 / (x^2 + 2*x + 5)", "(x^3 + 1) / (x - 2)", "1 / (x*(x + 1)^2)",
                          "(2*x + 3) / (x^2 + x + 1)", "1 / (x^2 - 2)", "x^2 / (x^2 + 4)", "1 / ((x - 1)*(x^2 + 1))"})
        check(f);
    CHECK_THROWS_AS(calculus::antiderivative(*P("1 / (x^2 + 1)^2"), "x"), std::invalid_argument);
}

TEST_CASE("substitution and by parts") {
    for (const char* f : {"2*x*cos(x^2)", "x*exp(x^2)", "exp(x) / (1 + exp(x))", "cos(x) * sin(x)^3", "log(x) / x",
                          "(2*x + 1) / (x^2 + x + 3)^2", "x * exp(x)", "x^2 * sin(x)", "x * cos(2*x)", "x * log(x)",
                          "log(2*x + 1)", "sin(x) * exp(cos(x))"})
        check(f);
}

TEST_CASE("what has no elementary antiderivative, or no rule here, throws") {
    CHECK_THROWS_AS(calculus::antiderivative(*P("exp(x^2)"), "x"), std::invalid_argument);
    CHECK_THROWS_AS(calculus::antiderivative(*P("sin(x) / x"), "x"), std::invalid_argument);
}

TEST_CASE("definite integrals agree with numerical integration") {
    for (const char* f : {"x^2", "sin(x)", "x * exp(x)", "1 / (1 + x^2)"}) {
        const ExprPtr F = calculus::antiderivative(*P(f), "x");
        Environment<double> lo, hi;
        lo.bind("x", 0.0);
        hi.bind("x", 1.0);
        const double exact = evaluate_real(*F, hi) - evaluate_real(*F, lo);
        const double numeric = evaluate_real(*P(std::string("integral(x, 0, 1, ") + f + ")"));
        CHECK(exact == doctest::Approx(numeric).epsilon(1e-9));
    }
}

TEST_CASE("squares of sin, cos and tan, inverse functions, and absolute values") {
    for (const char* f : {"sin(x)^2", "cos(3*x)^2", "tan(x)^2", "asin(x)", "acos(x)", "atan(x)", "asin(x/4)", "x*atan(x)", "abs(x)",
                          "abs(2*x - 1)", "x^(3/2)", "cos(x) * (1/cos(x))"})
        check(f);
    CHECK(I("x^(3/2)") == "2 / 5 * x ^ (5 / 2)");
}
