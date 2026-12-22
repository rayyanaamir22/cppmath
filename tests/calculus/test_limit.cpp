#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/calculus/limit.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include <cmath>
#include <limits>

using namespace cppmath;
using calculus::Side;

namespace {
core::ExprPtr P(const std::string& s) { return core::parse::Parser().parse(s); }
calculus::LimitResult L(const char* f, const char* a, Side side = Side::Both) {
    return calculus::limit(*P(f), "x", *P(a), side);
}
std::string exact(const char* f, const char* a, Side side = Side::Both) {
    const auto r = L(f, a, side);
    REQUIRE(r.exact);
    return core::pretty(*r.value);
}
const double inf = std::numeric_limits<double>::infinity();
} // namespace

TEST_CASE("limit laws and continuity") {
    CHECK(exact("x^2 + 3", "2") == "7");
    CHECK(exact("sqrt(x)", "0", Side::Right) == "0");
    CHECK(exact("atan(x)", "-inf") == "-(pi / 2)");
    CHECK(exact("exp(-x)", "inf") == "0");
    CHECK(exact("cos(x)", "pi") == "-1");
    CHECK(L("x^2 + 3", "2").method == "limit laws");
}

TEST_CASE("0/0 and inf/inf by L'Hôpital's rule") {
    const auto r = L("sin(x)/x", "0");
    CHECK(core::pretty(*r.value) == "1");
    CHECK(r.method == "L'Hôpital's rule (1 time)");
    CHECK(exact("(1 - cos(x))/x^2", "0") == "1 / 2");
    CHECK(exact("(exp(x) - 1 - x)/x^2", "0") == "1 / 2");
    CHECK(exact("(x^2 - 1)/(x - 1)", "1") == "2");
    CHECK(exact("(3*x^2 + 1)/(2*x^2 - x)", "inf") == "3 / 2");
    CHECK(exact("log(x)/x", "inf") == "0");
}

TEST_CASE("the other indeterminate forms") {
    CHECK(exact("x * log(x)", "0", Side::Right) == "0");        // 0 · ∞
    CHECK(exact("exp(-x) * x^5", "inf") == "0");               // 0 · ∞, five applications
    CHECK(exact("1/x - 1/sin(x)", "0") == "0");                // ∞ − ∞
    CHECK(exact("x^x", "0", Side::Right) == "1");              // 0⁰
    CHECK(exact("(1 + 1/x)^x", "inf") == "e");                 // 1^∞
    CHECK(exact("(1 + 2/x)^(3*x)", "inf") == "exp(6)");
    CHECK(exact("x^2 * sin(1/x)", "0") == "0");                // the squeeze theorem
    CHECK(L("x - log(x)", "inf").numeric == inf);              // ∞ − ∞ where one term dominates
}

TEST_CASE("1^inf by the standard limit (1 + a/u)^u -> e^a") {
    struct Case { const char *f, *a, *value; double numeric; };
    for (const Case& c : {Case{"(1 + 1/x)^x", "inf", "e", std::exp(1.0)},
                          Case{"(1 + 2/x)^(3*x)", "inf", "exp(6)", std::exp(6.0)},
                          Case{"(1 + x)^(1/x)", "0", "e", std::exp(1.0)},
                          Case{"(1 + 2*x)^(3/x)", "0", "exp(6)", std::exp(6.0)},
                          Case{"(1 - 1/x)^x", "inf", "exp(-1)", std::exp(-1.0)},
                          Case{"(1 + 1/x)^x", "-inf", "e", std::exp(1.0)}}) {
        CAPTURE(c.f);
        core::StepLog log;
        const auto r = calculus::limit(*P(c.f), "x", *P(c.a), Side::Both, &log);
        CHECK(r.exact);
        CHECK(core::pretty(*r.value) == c.value);
        CHECK(r.numeric == doctest::Approx(c.numeric));
        CHECK(r.method == "limit laws");   // that is, lhopital == 0
        // One step does it; at a finite point, the comparison of the two sides follows.
        REQUIRE(log.steps().size() == (std::string(c.a) == "0" ? 2 : 1));
        CHECK(log.steps()[0].title == "Use the standard limit $(1 + \\frac{a}{u})^{u} \\to e^{a}$");
        CHECK(log.steps()[0].latex.find("\\lim_{x \\to ") == 0);
        CHECK(log.steps()[0].substeps.empty());
        if (log.steps().size() == 2) CHECK(log.steps()[1].title == "Check both sides");
    }
    // Where (u − 1)·v needs L'Hôpital's rule, the exponential route still answers.
    core::StepLog log;
    const auto r = calculus::limit(*P("cos(x)^(1/x^2)"), "x", *P("0"), Side::Both, &log);
    CHECK(r.numeric == doctest::Approx(std::exp(-0.5)));
    CHECK(r.method.find("L'Hôpital's rule") == 0);
    CHECK(log.steps().front().title == "Rewrite as an exponential");
    // Inside a larger expression, the standard limit is one step and the evaluation another.
    core::StepLog sum;
    CHECK(core::pretty(*calculus::limit(*P("2 + (1 + 1/x)^x"), "x", *P("inf"), Side::Both, &sum).value) == "2 + e");
    REQUIRE(sum.steps().size() == 2);
    CHECK(sum.steps()[1].title == "Evaluate");
}

TEST_CASE("infinite limits and one-sided limits") {
    CHECK(L("1/x", "0", Side::Right).numeric == inf);
    CHECK(L("1/x", "0", Side::Left).numeric == -inf);
    CHECK(core::pretty(*L("1/x^2", "0").value) == "inf");
    CHECK(L("log(x)", "0", Side::Right).numeric == -inf);
    CHECK(L("tan(x)", "pi/2", Side::Left).numeric == inf);
    CHECK(L("tan(x)", "pi/2", Side::Right).numeric == -inf);
    CHECK(L("x^3", "-inf").numeric == -inf);
}

TEST_CASE("limits that don't exist") {
    CHECK_THROWS_WITH_AS(L("1/x", "0"), doctest::Contains("one-sided limits differ"), std::domain_error);
    CHECK_THROWS_WITH_AS(L("abs(x)/x", "0"), doctest::Contains("from the left -1, from the right 1"), std::domain_error);
    CHECK_THROWS_AS(L("sin(1/x)", "0"), std::domain_error);   // oscillates
    CHECK_THROWS_AS(L("sin(x)", "inf"), std::domain_error);
}

TEST_CASE("the numerical fallback") {
    // sqrt ratios cycle under L'Hôpital's rule, so this one is found numerically.
    const auto r = L("sqrt(x^2 + x) - x", "inf");
    CHECK_FALSE(r.exact);
    CHECK(r.numeric == doctest::Approx(0.5).epsilon(1e-9));
    CHECK(r.method == "numerical extrapolation");
    // A piecewise function: no symbolic rule for if, but the values settle.
    CHECK(L("if(x > 0, x^2, -x^2) / x", "0").numeric == doctest::Approx(0).epsilon(1e-9));
}

TEST_CASE("numeric_limit") {
    CHECK(calculus::numeric_limit(*P("sin(x)/x"), "x", 0) == doctest::Approx(1).epsilon(1e-10));
    CHECK(calculus::numeric_limit(*P("(1 + 1/x)^x"), "x", inf) == doctest::Approx(std::exp(1.0)).epsilon(1e-8));
    CHECK(calculus::numeric_limit(*P("1/x"), "x", 0, Side::Right) == inf);
    CHECK_THROWS_AS(calculus::numeric_limit(*P("1/x"), "x", 0), std::domain_error);
    CHECK_THROWS_AS(calculus::numeric_limit(*P("sin(1/x)"), "x", 0), std::domain_error);
}

TEST_CASE("bad input") {
    CHECK_THROWS_AS(calculus::limit(*P("x + y"), "x", *P("0")), std::invalid_argument);   // another free variable
    CHECK_THROWS_AS(calculus::limit(*P("x"), "x", *P("y")), std::invalid_argument);       // the point isn't closed
}

TEST_CASE("at the end of the domain") {
    CHECK(exact("sqrt(x)", "0") == "0");                                    // the limit from the side where it is defined
    CHECK(exact("log(x)", "0") == "-inf");
    CHECK_THROWS_AS(L("sqrt(x)", "0", Side::Left), std::domain_error);
    CHECK_THROWS_AS(L("log(x)", "-1"), std::domain_error);
    core::StepLog log;
    calculus::limit(*P("sqrt(x)"), "x", *P("0"), Side::Both, &log);
    CHECK(log.steps().front().title == "Approach from the right");
    for (const auto& s : log.steps()) CHECK(s.title != "Check both sides");
}
