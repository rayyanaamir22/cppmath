#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <cmath>
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/parse/Parser.hpp"

using namespace cppmath::core;

namespace {
ExprPtr P(const std::string& s) { return parse::Parser().parse(s); }
std::string S(const std::string& s) { return simplify(*P(s))->toString(); }
}

TEST_CASE("additive and multiplicative identities") {
    CHECK(S("x + 0") == "x");
    CHECK(S("0 + x") == "x");
    CHECK(S("x - 0") == "x");
    CHECK(S("0 - x") == "(-x)");
    CHECK(S("x * 1") == "x");
    CHECK(S("1 * x") == "x");
    CHECK(S("x * 0") == "0");
    CHECK(S("0 * x") == "0");
    CHECK(S("x * (-1)") == "(-x)");
    CHECK(S("x / 1") == "x");
    CHECK(S("x / (-1)") == "(-x)");
    CHECK(S("x - x") == "0");
    CHECK(S("(x + 1) - (x + 1)") == "0");
}

TEST_CASE("powers") {
    CHECK(S("x ^ 1") == "x");
    CHECK(S("x ^ 0") == "1");
    CHECK(S("1 ^ x") == "1");
    CHECK(S("0 ^ 2") == "0");
    CHECK(S("x ^ 2") == "(x ^ 2)");       // untouched
    CHECK(S("2 ^ 10") == "1024");
    CHECK(S("2 ^ (-1)") == "(2 ^ (-1))"); // not folded: would be inexact
    CHECK(S("0 ^ (-1)") == "(0 ^ (-1))"); // undefined, left alone
    CHECK(S("(-x) ^ 2") == "(x ^ 2)");    // an even power drops the sign
    CHECK(S("(-x) ^ 3") == "(-(x ^ 3))"); // an odd one pulls it out
    CHECK(S("(-pi) ^ 2 - 4") == "((pi ^ 2) - 4)");
}

TEST_CASE("signs are pulled outward and cancelled") {
    CHECK(S("--x") == "x");
    CHECK(S("---x") == "(-x)");
    CHECK(S("x + (-y)") == "(x - y)");
    CHECK(S("(-x) + y") == "(y - x)");
    CHECK(S("x - (-y)") == "(x + y)");
    CHECK(S("(-x) * y") == "(-(x * y))");
    CHECK(S("x * (-y)") == "(-(x * y))");
    CHECK(S("(-x) * (-y)") == "(x * y)");
    CHECK(S("(-x) / y") == "(-(x / y))");
    CHECK(S("x / (-y)") == "(-(x / y))");
    CHECK(S("(-x) / (-y)") == "(x / y)");
}

TEST_CASE("constant folding") {
    CHECK(S("2 + 3") == "5");
    CHECK(S("2 - 5") == "(-3)");           // negative numbers are neg(literal)
    CHECK(S("2 * 3 * 4") == "24");
    CHECK(S("6 / 3") == "2");
    CHECK(S("-(-3)") == "3");
    CHECK(S("-0") == "0");
    CHECK(S("(-2) * (-3)") == "6");
    CHECK(S("1 + 2 + x") == "(3 + x)");
    CHECK(S("x + 1 + 2") == "((x + 1) + 2)");   // no reassociation
}

TEST_CASE("folding is exact: inexact and undefined results are left symbolic") {
    CHECK(S("1 / 3") == "(1 / 3)");
    CHECK(S("7 / 2") == "(7 / 2)");
    CHECK(S("1 / 0") == "(1 / 0)");
    CHECK(S("0 / 0") == "(0 / 0)");
    CHECK(S("sin(1)") == "sin(1)");
    CHECK(S("exp(2)") == "exp(2)");
    CHECK(S("1e308 * 10") == "(1e+308 * 10)");   // would overflow to infinity
}

TEST_CASE("elementary functions at exact points") {
    CHECK(S("sin(0)") == "0");
    CHECK(S("tan(0)") == "0");
    CHECK(S("cos(0)") == "1");
    CHECK(S("exp(0)") == "1");
    CHECK(S("log(1)") == "0");
    CHECK(S("sqrt(0)") == "0");
    CHECK(S("sqrt(1)") == "1");
    CHECK(S("abs(-3)") == "3");
    CHECK(S("sin(x - x)") == "0");            // the argument simplifies first
    CHECK(S("exp(x * 0)") == "1");
}

TEST_CASE("exact logarithms and inverse trigonometric values") {
    CHECK(S("log(e)") == "1");
    CHECK(S("log(8) / log(2)") == "3");
    CHECK(S("log(4) / log(8)") == "(2 / 3)");
    CHECK(S("log(1/8) / log(2)") == "(-3)");
    CHECK(S("log(3) / log(2)") == "(log(3) / log(2))");       // irrational: stays
    CHECK(S("log(2) / log(1)") == "(log(2) / 0)");            // log(1) folds; no ratio is claimed
    CHECK(S("asin(1/2)") == "(pi / 6)");
    CHECK(S("asin(-1)") == "(-(pi / 2))");
    CHECK(S("acos(-1/2)") == "((2 * pi) / 3)");
    CHECK(S("acos(1)") == "0");
    CHECK(S("atan(1)") == "(pi / 4)");
    CHECK(S("atan(sqrt(3))") == "(pi / 3)");
    CHECK(S("asin(sqrt(2)/2)") == "(pi / 4)");
    CHECK(S("asin(1/3)") == "asin((1 / 3))");                 // not a standard angle: stays
}

TEST_CASE("exact values of sin, cos and tan at multiples of pi/6 and pi/4") {
    CHECK(S("sin(pi)") == "0");
    CHECK(S("cos(pi)") == "(-1)");
    CHECK(S("sin(pi/6)") == "(1 / 2)");
    CHECK(S("cos(pi/4)") == "(sqrt(2) / 2)");
    CHECK(S("sin(pi/3)") == "(sqrt(3) / 2)");
    CHECK(S("cos(2*pi/3)") == "(-(1 / 2))");
    CHECK(S("sin(-pi/6)") == "(-(1 / 2))");
    CHECK(S("sin(7*pi/4)") == "(-(sqrt(2) / 2))");
    CHECK(S("cos(3*pi/2)") == "0");
    CHECK(S("sin(4*pi)") == "0");
    CHECK(S("tan(pi/4)") == "1");
    CHECK(S("tan(5*pi/6)") == "(-(sqrt(3) / 3))");
    CHECK(S("tan(pi/2)") == "tan((pi / 2))");   // undefined: left alone
    CHECK(S("cos(pi/12)") == "cos((pi / 12))"); // 15 degrees: not tabled
    CHECK(S("sin(3)") == "sin(3)");             // no pi: not a tabled angle
    CHECK(S("sin(x + pi)") == "sin((x + pi))");
    // The forward and inverse tables agree.
    CHECK(S("asin(sin(pi/3))") == "(pi / 3)");
}

TEST_CASE("square roots of rational perfect squares") {
    CHECK(S("sqrt(4)") == "2");
    CHECK(S("sqrt(9/4)") == "(3 / 2)");
    CHECK(S("sqrt(0)") == "0");
    CHECK(S("sqrt(2)") == "sqrt(2)");
    CHECK(S("sqrt(8)") == "sqrt(8)");
    CHECK(S("sqrt(-4)") == "sqrt((-4))");
}

TEST_CASE("inverse functions and exact powers") {
    CHECK(S("exp(1)") == "e");
    CHECK(S("exp(log(x))") == "x");
    CHECK(S("log(exp(x))") == "x");
    CHECK(S("exp(-log(x))") == "(1 / x)");
    CHECK(S("exp(2*log(x))") == "(x ^ 2)");
    CHECK(S("exp(-(2*log(x)))") == "(1 / (x ^ 2))");
    CHECK(S("sqrt(x)^2") == "x");
    CHECK(S("sqrt(x^2)") == "sqrt((x ^ 2))");   // not x, which may be negative
    CHECK(S("4^(3/2)") == "8");
    CHECK(S("(8/27)^(1/3)") == "(2 / 3)");
    CHECK(S("8^(-2/3)") == "(1 / 4)");
    CHECK(S("(1/2)^2") == "(1 / 4)");
    CHECK(S("2^(1/2)") == "(2 ^ (1 / 2))");
    CHECK(S("(-8)^(1/3)") == "((-8) ^ (1 / 3))");
    CHECK(S("0^(3/2)") == "0");
    CHECK(S("abs(e)") == "e");
    CHECK(S("abs(exp(x))") == "exp(x)");
    CHECK(S("x / (1 / y)") == "(x * y)");
    CHECK(S("-x >= 0") == "(x <= 0)");
    CHECK(S("-x < 0") == "(x > 0)");
}

TEST_CASE("comparisons of numbers are decided") {
    CHECK(S("3 != 0") == "true");
    CHECK(S("1/3 < 1/2") == "true");
    CHECK(S("2 >= 2.5") == "false");
    CHECK(S("b != 0 and 3 != 0") == "(b != 0)");
    CHECK(S("x < 2") == "(x < 2)");
    CHECK(S("-b = 0") == "(b = 0)");
    CHECK(S("-(x + 1) != 0") == "((x + 1) != 0)");
}

TEST_CASE("nested clean-up works bottom-up") {
    CHECK(S("(x + 0) * (1 * y) + 0 * z") == "(x * y)");
    CHECK(S("((x * 1) + (0 * y)) ^ 1") == "x");
    CHECK(S("sin(x + 0) * 1 + cos(0 * x)") == "(sin(x) + 1)");
    CHECK(S("((1 * x) + (x * 1)) + ((0 * x) + (3 * 1))") == "((x + x) + 3)");
}

TEST_CASE("binders: operands are simplified and the binder is kept") {
    CHECK(S("sum(i, 1, 2 + 1, i * 1)") == "sum(i, 1, 3, i)");
    CHECK(S("prod(i, 0 + 1, n, i + 0)") == "prod(i, 1, n, i)");
    CHECK(S("sum(i, 1, 3, 0 * i)") == "sum(i, 1, 3, 0)");   // the binder stays even if the body is constant
}

TEST_CASE("the input is not modified, and the result is a new tree") {
    auto e = P("(x + 0) * 1");
    std::string before = e->toString();
    auto s = simplify(*e);
    CHECK(e->toString() == before);
    CHECK(s->toString() == "x");
    auto already = P("x + y");
    CHECK(simplify(*already)->equals(*already));
    CHECK(simplify(*already).get() != already.get());
}

TEST_CASE("simplify is idempotent and preserves the value") {
    const char* corpus[] = {
        "(x + 0) * (1 * y) + 0 * z",         "x - (-y) + (-x) * (-y)",    "2 * 3 + x * (4 - 4)",
        "(-x) / (-y) + x / 1",               "x ^ 1 + x ^ 0 + 1 ^ x",     "-(-(-x)) + 0 - (-y)",
        "sin(0) + cos(0) * exp(0) - log(1)", "(x + 1) * (x - 1) - (x * x - 1)",
        "sum(i, 1, 3 + 1, i * 1 + 0) * (2 - 2 + x)", "x * (-1) + (-1) * y + (-2) * (-x)",
        "((1 + 2) * x) ^ (3 - 2)",           "abs(-3) * x - sqrt(1) * y",
    };
    for (const char* src : corpus) {
        INFO("expression: " << src);
        auto e = P(src);
        auto once = simplify(*e);
        CHECK(simplify(*once)->equals(*once));   // idempotent
        for (double x : {-1.5, 0.0, 0.7, 3.0}) {
            for (double y : {-2.0, 0.5, 4.0}) {
                Environment<double> env;
                env.bind("x", x);
                env.bind("y", y);
                env.bind("z", 1.0);
                INFO("x=" << x << " y=" << y);
                CHECK(evaluate_real(*once, env) == doctest::Approx(evaluate_real(*e, env)).epsilon(1e-12));
            }
        }
    }
}

TEST_CASE("simplify removes sub-expressions that would have failed (documented trade-off)") {
    // 0 * log(0) is an error to evaluate, but simplifies to 0: the identities are assumed to hold.
    auto e = P("0 * log(0)");
    CHECK_THROWS_AS(evaluate_real(*e), std::invalid_argument);
    CHECK(evaluate_real(*simplify(*e)) == 0.0);
}

TEST_CASE("the imaginary unit: powers repeat with period 4") {
    CHECK(S("i ^ 2") == "(-1)");
    CHECK(S("i ^ 3") == "(-i)");
    CHECK(S("i ^ 4") == "1");
    CHECK(S("i ^ 101") == "i");
    CHECK(S("i ^ (-1)") == "(-i)");
    CHECK(S("i * i") == "(-1)");
    CHECK(S("(2 * i) * (3 * i)") == "(-6)");
    CHECK(S("x * i * i") == "(-x)");
    CHECK(S("1 / i") == "(-i)");
    CHECK(S("abs(i)") == "1");
    CHECK(S("i + 0") == "i");
    CHECK(combine_like_terms(*P("2*i + 3*i"))->toString() == "(5 * i)");
}
