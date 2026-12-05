#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Match.hpp"
#include "cppmath/core/parse/LatexParser.hpp"
#include "cppmath/core/parse/Parser.hpp"

using namespace cppmath::core;

namespace {
ExprPtr P(const std::string& s) { return parse::Parser().parse(s); }
ExprPtr L(const std::string& s) { return parse::LatexParser().parse(s); }

// The slot convention of the identities: u and v contain x, every other letter doesn't.
bool slots(const std::string& var, const Expression& e) {
    const bool has_x = contains_variable(e, "x");
    return (var == "u" || var == "v") ? has_x : !has_x;
}

std::string bound(const Bindings& b, const std::string& name) { return b.at(name)->toString(); }
}

TEST_CASE("variables match any subtree; operators and numbers match themselves") {
    const ExprPtr subject = P("2 ^ (x + 1)");   // the bindings point into it, so it must stay alive
    auto b = match(*P("a ^ u"), *subject);
    REQUIRE(b);
    CHECK(bound(*b, "a") == "2");
    CHECK(bound(*b, "u") == "(x + 1)");

    CHECK(match(*P("a ^ u = 1"), *P("3 ^ x = 1")));
    CHECK_FALSE(match(*P("a ^ u = 1"), *P("3 ^ x = 2")));       // the literal 1 must match 1
    CHECK_FALSE(match(*P("sin(u)"), *P("cos(x)")));             // different operators
    CHECK_FALSE(match(*P("u + c"), *P("2 * x")));               // matching is structural
}

TEST_CASE("a repeated variable must match equal trees") {
    const ExprPtr subject = P("2 ^ x = 2 ^ (3 * x)");
    auto b = match(*P("a ^ u = a ^ v"), *subject);
    REQUIRE(b);
    CHECK(bound(*b, "v") == "(3 * x)");
    CHECK_FALSE(match(*P("a ^ u = a ^ v"), *P("2 ^ x = 3 ^ x")));
    CHECK(match(*L("\\left|u\\right| = \\left|v\\right|"), *P("abs(x) = abs(x - 1)")));
}

TEST_CASE("slot tests, and commutative operators in either order") {
    const ExprPtr subject = P("x * 3 = 6");
    auto b = match(*L("c u = b"), *subject, slots);    // c must be free of x, so the factors are swapped
    REQUIRE(b);
    CHECK(bound(*b, "c") == "3");
    CHECK(bound(*b, "u") == "x");
    CHECK(match(*L("u + c = b"), *P("2 + sin(x) = 1"), slots));
    CHECK_FALSE(match(*L("u + c = b"), *P("x + x = 1"), slots));   // c would contain x
    CHECK_FALSE(match(*L("u - c = b"), *P("2 - x = 1"), slots));   // subtraction isn't commutative
    CHECK(match(*L("c - u = b"), *P("2 - x = 1"), slots));
    CHECK_FALSE(match(*L("a^{u} = 1"), *P("x ^ 2 = 1"), slots));   // the base contains x
}

TEST_CASE("LaTeX and plain patterns are the same trees") {
    CHECK(match(*L("\\log_{a} u = b"), *P("log(x) / log(2) = 3")));
    CHECK(match(*L("e^{u} = b"), *P("exp(2 * x) = 5")));
    CHECK(match(*L("\\sqrt{u} = b"), *P("sqrt(x) = 2")));
}

TEST_CASE("instantiate replaces the bound variables and leaves the rest") {
    const ExprPtr subject = P("2 ^ (x + 1) = 8");
    auto b = match(*L("a^{u} = b"), *subject, slots);
    REQUIRE(b);
    CHECK(instantiate(*L("u = \\frac{\\ln b}{\\ln a}"), *b)->toString() == "((x + 1) = (log(8) / log(2)))");
    CHECK(instantiate(*L("u = 2k"), *b)->toString() == "((x + 1) = (2 * k))");
}
