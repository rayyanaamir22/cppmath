#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/core/Complex.hpp"
#include "cppmath/core/ComplexInterpretation.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/parse/LatexParser.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include <cmath>
#include <random>
#include <stdexcept>

using namespace cppmath::core;

namespace {
ExprPtr P(const std::string& s) { return parse::Parser().parse(s); }
std::string R(const std::string& s) { return pretty(*rectangular(*P(s))); }
} // namespace

TEST_CASE("rectangular form: arithmetic with i^2 = -1") {
    CHECK(R("(1 + 2i)(3 - i)") == "5 + 5 * i");
    CHECK(R("1 / (1 + i)") == "1 / 2 - 1 / 2 * i");
    CHECK(R("(2 + 3i) / (1 - i)") == "-(1 / 2) + 5 / 2 * i");
    CHECK(R("(1 + i)^8") == "16");
    CHECK(R("i^7") == "-i");
    CHECK(R("(1 + i)^(-2)") == "-(1 / 2 * i)");
    CHECK(R("abs(3 + 4i)") == "5");
    CHECK(R("x + y*i") == "x + i * y");        // variables are real
    CHECK(R("(x + i)(x - i)") == "x ^ 2 + 1");
    CHECK(R("7") == "7");
    CHECK_THROWS_AS(rectangular(*P("sin(i)")), std::invalid_argument);
    CHECK_THROWS_AS(rectangular(*P("2^i")), std::invalid_argument);
    CHECK_FALSE(complex_parts(*P("sqrt(i)")).has_value());
}

TEST_CASE("Euler's formula: e^{a + bi} = e^a (cos b + i sin b)") {
    CHECK(R("exp(i * pi)") == "-1");                          // Euler's identity
    CHECK(R("exp(i * pi) + 1") == "0");
    CHECK(R("exp(i * pi / 3)") == "1 / 2 + sqrt(3) / 2 * i");
    CHECK(R("e^(i * pi / 2)") == "i");                        // e^u as well as exp(u)
    CHECK(R("exp(i * x)") == "cos(x) + i * sin(x)");
    CHECK(R("exp(i * x) + exp(-i * x)") == "2 * cos(x)");     // and back: cos and sin from exponentials
    CHECK(R("(exp(i * x) - exp(-i * x)) / (2 * i)") == "sin(x)");
    CHECK(pretty(*euler(*P("exp(1 + i * t)"))) == "e * (cos(t) + i * sin(t))");
    CHECK(pretty(*euler(*P("x + exp(i * x)"))) == "x + (cos(x) + i * sin(x))");   // the rest is left alone
    CHECK(pretty(*euler(*P("exp(x)"))) == "exp(x)");
}

TEST_CASE("De Moivre's formula: (cos u + i sin u)^n = cos(nu) + i sin(nu)") {
    CHECK(R("(cos(x) + i * sin(x))^3") == "cos(3 * x) + i * sin(3 * x)");
    CHECK(R("(cos(pi / 6) + i * sin(pi / 6))^6") == "-1");
}

TEST_CASE("simplify applies Euler's formula where the value is exact") {
    CHECK(pretty(*simplify(*P("exp(i * pi)"))) == "-1");
    CHECK(pretty(*simplify(*P("exp(2 * i * pi)"))) == "1");
    CHECK(pretty(*simplify(*P("exp(i * pi / 4)"))) == "sqrt(2) / 2 + sqrt(2) / 2 * i");
    CHECK(pretty(*simplify(*P("exp(i * x)"))) == "exp(i * x)");   // not exact: kept compact
    CHECK(pretty(*simplify(*P("exp(i)"))) == "exp(i)");
    CHECK(pretty(*simplify(*P("cos(-x) + sin(-x)"))) == "cos(x) - sin(x)");   // parity, which Euler's formula needs
}

TEST_CASE("LaTeX: i is written next to its coefficient") {
    CHECK(latex(*rectangular(*P("exp(i * x)"))) == "\\cos\\left(x\\right) + i\\sin\\left(x\\right)");
    CHECK(latex(*rectangular(*P("exp(i * pi / 3)"))) == "\\frac{1}{2} + \\frac{\\sqrt{3}}{2}i");
    const auto e = rectangular(*P("exp(i * x)"));
    CHECK(parse::LatexParser().parse(latex(*e))->equals(*e));   // and reads back
}

TEST_CASE("rectangular form agrees with evaluation over C") {
    const char* inputs[] = {"(1 + 2i)(3 - i)", "1 / (2 - 3i)", "exp(1 + 2i)", "(cos(0.3) + i*sin(0.3))^5", "(1 - i)^(-3)",
                            "abs(exp(i) + 1)", "exp(i * pi / 6) * (2 + i)"};
    for (const char* text : inputs) {
        INFO(text);
        const auto direct = evaluate_complex(*P(text));
        const auto written = evaluate_complex(*rectangular(*P(text)));
        CHECK(std::abs(direct - written) <= 1e-12 * (1 + std::abs(direct)));
    }
    std::mt19937 rng(31);   // random products and quotients of Gaussian integers
    for (int t = 0; t < 50; ++t) {
        auto gaussian = [&]() {
            return "(" + std::to_string(static_cast<int>(rng() % 11) - 5) + " + " + std::to_string(static_cast<int>(rng() % 11) - 5) + "i)";
        };
        const std::string text = gaussian() + " * " + gaussian() + " / " + "(1 + " + std::to_string(1 + rng() % 5) + "i)";
        INFO(text);
        const auto direct = evaluate_complex(*P(text));
        const auto written = evaluate_complex(*rectangular(*P(text)));
        CHECK(std::abs(direct - written) <= 1e-12 * (1 + std::abs(direct)));
    }
}
