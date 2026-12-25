#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/calculus/continuity.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include <cmath>
#include <stdexcept>

using namespace cppmath;
using calculus::Discontinuity;

namespace {
std::vector<Discontinuity> D(const char* f, double a, double b) { return calculus::discontinuities(*core::parse::Parser().parse(f), "x", a, b); }
const double pi = std::acos(-1.0);
} // namespace

TEST_CASE("points where an expression is not continuous") {
    auto d = D("1/(x - 1) + tan(x)", 0, 4);
    REQUIRE(d.size() == 2);
    CHECK(d[0].from == doctest::Approx(1));
    CHECK(d[0].reason == "a denominator is 0");
    CHECK(d[1].from == doctest::Approx(pi / 2));
    CHECK(d[1].is_point());
    d = D("1/x^2", -1, 1);                       // touches 0 without changing sign
    REQUIRE(d.size() == 1);
    CHECK(d[0].from == doctest::Approx(0).epsilon(1e-9));
    d = D("log(x^2)", -1, 1);                     // log of 0 at one point
    REQUIRE(d.size() == 1);
    CHECK(d[0].is_point());
    d = D("if(x < 0.5, 1, 2)", 0, 1);            // a jump
    REQUIRE(d.size() == 1);
    CHECK(d[0].from == doctest::Approx(0.5));
    CHECK(D("if(x < 0.5, x, x)", 0, 1).empty());  // the same on both sides: no jump
    CHECK(D("x^(-2)", -1, 1).size() == 1);
}

TEST_CASE("intervals where an expression is undefined") {
    auto d = D("sqrt(x)", -2, 3);
    REQUIRE(d.size() == 1);
    CHECK(d[0].from == doctest::Approx(-2));
    CHECK(d[0].to == doctest::Approx(0).epsilon(1e-9));
    d = D("log(x)", -1, 1);                       // (-1, 0), and 0 itself
    REQUIRE(d.size() == 1);
    CHECK(d[0].to == doctest::Approx(0).epsilon(1e-9));
    d = D("asin(x)", -2, 2);                      // outside [-1, 1] on both sides
    REQUIRE(d.size() == 2);
    CHECK(d[0].to == doctest::Approx(-1));
    CHECK(d[1].from == doctest::Approx(1));
    CHECK(D("2^x", -5, 5).empty());
    CHECK_FALSE(D("(-2)^x", 0, 1).empty());
}

TEST_CASE("continuous functions have none") {
    for (const char* f : {"x^2 + sin(x)", "exp(-x^2)", "abs(x)", "sqrt(x^2 + 1)", "1/(x^2 + 1)", "atan(x)", "log(x)"})
        CHECK(calculus::continuous_on(*core::parse::Parser().parse(f), "x", 0.5, 3));
    CHECK_THROWS_AS(D("x", 1, 0), std::invalid_argument);
    CHECK_THROWS_AS(D("x + y", 0, 1), std::invalid_argument);
}
