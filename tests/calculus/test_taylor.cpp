#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/calculus/taylor.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include <cmath>

using namespace cppmath;

namespace {
core::ExprPtr P(const std::string& s) { return core::parse::Parser().parse(s); }
std::string T(const char* f, const char* a, unsigned n) { return core::pretty(*calculus::taylor(*P(f), "x", *P(a), n)); }
double at(const core::Expression& e, double x) {
    core::Environment<double> env;
    env.bind("x", x);
    return core::evaluate_real(e, env);
}
} // namespace

TEST_CASE("the classic series about 0") {
    CHECK(T("exp(x)", "0", 4) == "1 + x + x ^ 2 / 2 + x ^ 3 / 6 + x ^ 4 / 24");
    CHECK(T("sin(x)", "0", 7) == "x - x ^ 3 / 6 + x ^ 5 / 120 - x ^ 7 / 5040");
    CHECK(T("cos(x)", "0", 6) == "1 - x ^ 2 / 2 + x ^ 4 / 24 - x ^ 6 / 720");
    CHECK(T("1/(1-x)", "0", 3) == "1 + x + x ^ 2 + x ^ 3");
    CHECK(T("sqrt(1+x)", "0", 3) == "1 + x / 2 - x ^ 2 / 8 + x ^ 3 / 16");
    CHECK(T("tan(x)", "0", 5) == "x + x ^ 3 / 3 + 2 * x ^ 5 / 15");
    CHECK(T("atan(x)", "0", 5) == "x - x ^ 3 / 3 + x ^ 5 / 5");
    CHECK(T("exp(x) * sin(x)", "0", 5) == "x + x ^ 2 + x ^ 3 / 3 - x ^ 5 / 30");
}

TEST_CASE("about other points, exact coefficients") {
    CHECK(T("log(x)", "1", 3) == "x - 1 - (x - 1) ^ 2 / 2 + (x - 1) ^ 3 / 3");
    CHECK(T("x^3 - 2*x", "2", 5) == "4 + 10 * (x - 2) + 6 * (x - 2) ^ 2 + (x - 2) ^ 3");   // a polynomial is its own
    // sin about pi/6 has exact irrational coefficients: 1/2, sqrt(3)/2, -1/4, -sqrt(3)/12.
    const auto c = calculus::taylor_coefficients(*P("sin(x)"), "x", *P("pi/6"), 3);
    CHECK(core::evaluate_real(*c[0]) == doctest::Approx(0.5));
    CHECK(core::evaluate_real(*c[1]) == doctest::Approx(std::sqrt(3.0) / 2));
    CHECK(core::evaluate_real(*c[2]) == doctest::Approx(-0.25));
    CHECK(core::evaluate_real(*c[3]) == doctest::Approx(-std::sqrt(3.0) / 12));
    CHECK(T("cos(x)", "pi", 2) == "(x - pi) ^ 2 / 2 - 1");   // simplify writes -1 + t as t - 1
}

TEST_CASE("symbolic parameters stay in the coefficients") {
    const auto c = calculus::taylor_coefficients(*P("exp(t * x)"), "x", *P("0"), 3);
    core::Environment<double> env;
    env.bind("t", 2.0);
    for (unsigned k = 0; k <= 3; ++k) CHECK(core::evaluate_real(*c[k], env) == doctest::Approx(std::pow(2.0, k) / std::tgamma(k + 1.0)));
}

TEST_CASE("the polynomial approximates the function, with the error of the next term") {
    const auto p = calculus::taylor(*P("exp(x) * cos(x)"), "x", *P("0"), 8);
    for (double x : {0.05, 0.1, 0.2}) {
        const double err = std::abs(at(*p, x) - std::exp(x) * std::cos(x));
        CHECK(err < std::pow(x, 9));   // the remainder is O(x^9)
    }
}

TEST_CASE("as an exact polynomial") {
    const auto p = calculus::taylor_polynomial(*P("exp(x)"), "x", *P("0"), 5);
    REQUIRE(p.degree() == 5);
    CHECK(p.coefficient(3) == number_theory::BigRational(number_theory::BigInteger(1), number_theory::BigInteger(6)));
    CHECK(p.coefficient(5) == number_theory::BigRational(number_theory::BigInteger(1), number_theory::BigInteger(120)));
    // log(1 + x) = x - x^2/2 + x^3/3: the coefficient of x^0 is 0.
    const auto q = calculus::taylor_polynomial(*P("log(1 + x)"), "x", *P("0"), 3);
    CHECK(q.coefficient(0) == number_theory::BigRational(0));
    CHECK(q.coefficient(2) == number_theory::BigRational(number_theory::BigInteger(-1), number_theory::BigInteger(2)));
    CHECK_THROWS_AS(calculus::taylor_polynomial(*P("sin(x)"), "x", *P("1"), 2), std::invalid_argument);   // sin(1)
}

TEST_CASE("errors") {
    CHECK_THROWS_AS(calculus::taylor(*P("sqrt(x)"), "x", *P("0"), 2), std::domain_error);   // not differentiable at 0
    CHECK_THROWS_AS(calculus::taylor(*P("1/x"), "x", *P("0"), 1), std::domain_error);
    CHECK(T("5", "0", 3) == "5");
    CHECK(T("x", "3", 0) == "3");
}
