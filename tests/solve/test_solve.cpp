#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/core/Constant.hpp"
#include <cmath>
#include <stdexcept>
#include "cppmath/algebra/expression.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/parse/ParseError.hpp"
#include "cppmath/numerics/expression.hpp"
#include "cppmath/solve/solve.hpp"

using namespace cppmath;
using solve::Kind;

namespace {
core::ExprPtr parse(const std::string& s) { return core::parse::Parser().parse(s); }

// Every solution, put back into every equation: exact values must make lhs - rhs exactly 0 (with exact arithmetic
// where the values are rational, else to rounding), numeric ones nearly 0.
void check_solutions(const std::string& text, const solve::SolutionSet& s) {
    INFO(text << "  ->  " << s.toString());
    for (const auto& eq : solve::parse_equations(text)) {
        const auto f = eq.difference();
        for (const auto& p : s.points) {
            core::Environment<double> env;
            core::Substitution sub;
            for (const auto& k : s.integers) {   // a periodic family: check its member at k = 0
                env.bind(k, 0);
                sub.bind(k, core::Constant(0));
            }
            bool exact = true;
            for (const auto& kv : p.values) {
                env.bind(kv.first, kv.second.numeric);
                if (kv.second.is_exact()) sub.bind(kv.first, *kv.second.exact);
                else exact = false;
            }
            const double residual = core::evaluate_real(*f, env);
            CHECK(std::fabs(residual) <= 1e-9 * (1 + std::fabs(p.values.begin()->second.numeric)));
            if (exact) {
                const auto substituted = core::simplify(*sub.apply(*f));
                CHECK(std::fabs(core::evaluate_real(*substituted)) <= 1e-12);
                bool rational = true;   // rational answers must give exactly zero; surds were evaluated above
                number_theory::BigRational value;
                try {
                    value = algebra::exact_value(*substituted);
                } catch (const std::invalid_argument&) {
                    rational = false;
                }
                if (rational) CHECK(value.sign() == 0);
            }
        }
    }
}

solve::SolutionSet check(const std::string& text, const solve::SolveOptions& options = {}) {
    const auto s = solve::solve(text, options);
    check_solutions(text, s);
    return s;
}
}

TEST_CASE("exact roots of polynomial equations") {
    auto s = check("x^2 = 2");
    CHECK(s.toString() == "x = -sqrt(2) or x = sqrt(2)");
    CHECK(s.is_exact());
    CHECK(s.method == "exact: factored over Q");

    s = check("6x^2 + 5x + 1 = 0");
    CHECK(s.toString() == "x = -(1 / 2) or x = -(1 / 3)");

    s = check("(x - 1)^3 * (x + 2) = 0");
    REQUIRE(s.points.size() == 2);
    CHECK(s.points[0].values.at("x").multiplicity == 1);
    CHECK(s.points[1].values.at("x").multiplicity == 3);

    s = check("x^2 - x - 1 = 0");                             // the golden ratio
    CHECK(s.toString() == "x = (1 - sqrt(5)) / 2 or x = (1 + sqrt(5)) / 2");
    s = check("2x^2 - 12 = 0");                               // sqrt(24)/2 = sqrt(6): square factors come out
    CHECK(s.toString() == "x = -sqrt(6) or x = sqrt(6)");
    s = check("x^2 = 0.5");                                   // decimals are exact
    CHECK(s.is_exact());

    s = check("x^2 + 1 = 0");
    CHECK(s.kind == Kind::None);
    REQUIRE(s.notes.size() == 1);
    CHECK(s.notes[0].find("complex") != std::string::npos);

    s = check("(x^3 - x - 1) * (x - 5) = 0");                 // an irreducible cubic factor
    CHECK(s.points.size() == 2);
    CHECK_FALSE(s.is_exact());
    CHECK(s.points[0].values.at("x").numeric == doctest::Approx(1.3247179572447));
    CHECK(s.points[1].values.at("x").is_exact());

    s = check("x^4 = 10^40");                                 // larger than a double holds exactly
    CHECK(s.is_exact());
    CHECK(s.points[1].values.at("x").numeric == doctest::Approx(1e10));
}

TEST_CASE("identities, contradictions and constants") {
    CHECK(solve::solve("x + 1 = x + 1").kind == Kind::All);
    CHECK(solve::solve("x + 1 = x").kind == Kind::None);
    CHECK(solve::solve("(x + 1)^2 = x^2 + 2x + 1").kind == Kind::All);
    CHECK(solve::solve("2 = 2").kind == Kind::All);
    CHECK(solve::solve("pi = 3").kind == Kind::None);
}

TEST_CASE("polynomials with irrational coefficients, and other equations, numerically") {
    auto s = check("pi * x = 1");                             // divided by pi, exactly (an identity)
    REQUIRE(s.points.size() == 1);
    CHECK(s.points[0].values.at("x").numeric == doctest::Approx(1 / M_PI));
    CHECK(s.toString() == "x = 1 / pi");

    s = check("pi * x^2 + x = 1");                            // a real polynomial: numeric roots
    CHECK(s.points.size() == 2);
    CHECK_FALSE(s.is_exact());

    s = check("cos(x) = x");
    REQUIRE(s.points.size() == 1);
    CHECK(s.points[0].values.at("x").numeric == doctest::Approx(0.7390851332151607));
    CHECK(s.toString() == "x ≈ 0.739085133215");

    s = check("exp(x) = 3");
    REQUIRE(s.points.size() == 1);
    CHECK(s.points[0].values.at("x").numeric == doctest::Approx(std::log(3.0)));

    s = check("sin(x) = x / 5", {{}, -10, 10, 4000});          // 0 and ±2.5957...
    CHECK(s.points.size() == 3);
    s = check("1/x = 0");                                     // a rational equation: proven to have no root
    CHECK(s.points.empty());
    CHECK(s.kind == Kind::None);
    s = check("tan(x) = x / 1000", {{}, 1, 2, 4000});         // a pole at π/2 is not reported as a root
    CHECK(s.points.empty());
    CHECK(s.kind == Kind::Finite);
    CHECK(s.toString() == "no solution found");
    s = check("log(x) = 1");                                  // undefined for x <= 0
    REQUIRE(s.points.size() == 1);
    CHECK(s.points[0].values.at("x").numeric == doctest::Approx(M_E));
}

TEST_CASE("linear systems") {
    auto s = check("2x + y = 1; x - y = 2");
    CHECK(s.toString() == "x = 1, y = -1");
    CHECK(s.method == "exact: Gaussian elimination over Q (2 equations, rank 2)");

    s = check("x + y + z = 6\n2x - y + z/2 = 1.5\nx/3 + y - z = -2/3");
    REQUIRE(s.points.size() == 1);
    CHECK(s.points[0].values.at("x").numeric == doctest::Approx(1));
    CHECK(s.points[0].values.at("y").numeric == doctest::Approx(2));
    CHECK(s.points[0].values.at("z").numeric == doctest::Approx(3));

    s = check("x + 2y = 1; 2x + 4y = 3");
    CHECK(s.kind == Kind::None);

    s = solve::solve("x + 2y = 1; 2x + 4y = 2");
    CHECK(s.kind == Kind::Parametric);
    CHECK(s.free == std::vector<std::string>{"y"});
    CHECK(s.toString() == "y free; x = 1 - 2 * y");

    s = check("3x = 1");                                       // one linear equation is exact too
    CHECK(s.toString() == "x = 1 / 3");

    solve::SolveOptions only_x;
    only_x.variables = {"x"};
    CHECK(solve::solve("x + a = 1", only_x).toString() == "x = 1 - a");   // `a` is a parameter
}

TEST_CASE("errors") {
    CHECK_THROWS_AS(solve::solve("y' + y = x"), std::invalid_argument);             // a differential equation
    CHECK_THROWS_AS(solve::solve("\\frac{dy}{dx} = 3y"), std::invalid_argument);
    try {
        solve::solve("x + 1 = 2; x + * 3");
        FAIL("expected a parse error");
    } catch (const core::parse::ParseError& e) {
        CHECK(e.span().column == 16);                          // positioned in the whole text, not the statement
    }
    CHECK_THROWS_AS(solve::solve("x < 2"), std::invalid_argument);           // inequalities: a later stage
    CHECK_THROWS_AS(solve::solve("x^2 + y^2 = 1; x = y"), std::invalid_argument);
    CHECK_THROWS_AS(solve::solve("x * y = 1"), std::invalid_argument);
    CHECK(solve::parse_equations("x = 1;;  ; x^2\n").size() == 2);
}

TEST_CASE("numerics on expressions") {
    const auto f = parse("x^3 - 2*x - 5");
    CHECK(numerics::newton(*f, "x", 2) == doctest::Approx(2.0945514815423265));
    const auto roots = numerics::find_roots(*parse("x^3 - x"), "x", -2, 2, 1001);
    REQUIRE(roots.size() == 3);
    CHECK(roots[1] == doctest::Approx(0).scale(1));
    CHECK(numerics::find_roots(*parse("tan(x)"), "x", 1, 2).empty());   // a pole at π/2, no root
}

TEST_CASE("LaTeX input and output") {
    auto s = check("\\frac{1}{x} = 5");                          // issue #17's example, now exact
    CHECK(s.toString() == "x = 1 / 5");
    CHECK(s.toLatex() == "x = \\frac{1}{5}");
    CHECK(s.method == "exact: rational equation, denominators cleared");

    s = check("$$x^{2} = 2$$");
    CHECK(s.toLatex() == "x = -\\sqrt{2} \\quad\\text{or}\\quad x = \\sqrt{2}");
    s = check("x^{2} - x - 1 = 0");
    CHECK(s.toLatex() == "x = \\frac{1 - \\sqrt{5}}{2} \\quad\\text{or}\\quad x = \\frac{1 + \\sqrt{5}}{2}");

    s = check("2x + y = 1 \\\\ x - y = 2");                     // a line break separates equations
    CHECK(s.toString() == "x = 1, y = -1");
    CHECK(s.toLatex() == "x = 1,\\; y = -1");
    s = check("\\begin{aligned} x + y &= 3 \\\\ x - y &= 1 \\end{aligned}");
    CHECK(s.toString() == "x = 2, y = 1");

    s = check("\\cos x = x");
    CHECK(s.toLatex() == "x \\approx 0.739085133215");
    CHECK(solve::solve("x + 2y = 1; 2x + 4y = 2").toLatex() == "y \\text{ free},\\quad x = 1 - 2y");

    // auto-detection, and forcing a syntax
    CHECK(solve::solve("xy = 1; x = 1").toString() == "x = 1, xy = 1");  // plain text: xy is one name
    solve::SolveOptions latex;
    latex.syntax = solve::Syntax::Latex;
    CHECK(solve::parse_equations("xy = 2", {}, solve::Syntax::Latex)[0].lhs->equals(*parse("x*y")));   // in LaTeX, x·y
    solve::SolveOptions plain;
    plain.syntax = solve::Syntax::Plain;
    CHECK_THROWS_AS(solve::solve("\\frac{1}{x} = 5", plain), core::parse::ParseError);

    // equations print back as LaTeX that reads as the same equation
    for (const auto& eq : solve::parse_equations("\\frac{x^{2} + 1}{2} = \\sqrt{x} \\\\ \\sin x = e^{x}")) {
        const auto again = solve::parse_equations(eq.toLatex(), {}, solve::Syntax::Latex);
        REQUIRE(again.size() == 1);
        CHECK(again[0].lhs->equals(*eq.lhs));
        CHECK(again[0].rhs->equals(*eq.rhs));
    }

    // errors in a later LaTeX statement point into the whole text
    try {
        solve::solve("x = 1 \\\\ \\foo");
        FAIL("expected a parse error");
    } catch (const core::parse::ParseError& e) {
        CHECK(e.span().column == 10);
    }
}

TEST_CASE("rational equations") {
    auto s = check("(x^2 - 1)/(x - 1) = 0");
    CHECK(s.toString() == "x = -1");                              // 1 cancels, and is a pole
    s = check("x/(x - 1) = 1/(x - 1)");
    CHECK(s.kind == Kind::None);                                  // x - 1 cancels: 1 is never even a candidate
    s = check("x^2/x = 0");                                       // simplify can't cancel this; the pole check drops 0
    CHECK(s.kind == Kind::None);
    REQUIRE(s.notes.size() == 1);
    CHECK(s.notes[0] == "x = 0 is left out: a denominator is 0 there");
    s = check("1/x + 1/(x + 1) = 1");                             // x^2 - x - 1 = 0 after clearing
    CHECK(s.toString() == "x = (1 - sqrt(5)) / 2 or x = (1 + sqrt(5)) / 2");
    s = check("x^(-2) = 4");
    CHECK(s.toString() == "x = -(1 / 2) or x = 1 / 2");
    s = solve::solve("(x - 1)/(x - 1) = 1");
    CHECK(s.kind == Kind::All);
    REQUIRE(s.notes.size() == 1);
    CHECK(s.notes[0] == "except where a denominator is 0");
}

TEST_CASE("one square root: isolated, squared, and the false roots dropped") {
    auto answer = [](const char* text) { return solve::solve(text).toString(); };
    CHECK(answer("sqrt(x) = x - 2") == "x = 4");                        // x = 1 comes from squaring
    CHECK(answer("x - 2 = sqrt(x)") == "x = 4");
    CHECK(answer("2*sqrt(x) = x") == "x = 0 or x = 4");
    CHECK(answer("sqrt(x) = x - 1") == "x = (3 + sqrt(5)) / 2");
    CHECK(answer("sqrt(x^2 + 1) = x") == "no solution");
    CHECK(answer("sqrt(x) + x + 1 = 7") == "x = 4");
    CHECK(answer("sqrt(x) = sqrt(2*x - 1)") == "x = 1");
    CHECK(answer("sqrt(x - 2) = sqrt(1 - x)") == "no solution");        // equal at 3/2, where both are undefined
    CHECK(solve::solve("sqrt(x) = x - 2").is_exact());
    const auto s = solve::solve("sqrt(x^2) = x");                       // every x >= 0, not a list
    REQUIRE(s.kind == Kind::Condition);
    CHECK(s.condition->toString() == "(x >= 0)");
}

TEST_CASE("pure powers have exact roots") {
    auto answer = [](const char* text) { return solve::solve(text).toString(); };
    CHECK(answer("x^3 = 2") == "x = 2 ^ (1 / 3)");
    CHECK(answer("x^3 = -2") == "x = -2 ^ (1 / 3)");
    CHECK(answer("x^6 = 5") == "x = -5 ^ (1 / 6) or x = 5 ^ (1 / 6)");
    CHECK(solve::solve("x^4 = -1").kind == Kind::None);
    CHECK(answer("x^(1/3) = 2") == "x = 8");
}

TEST_CASE("absolute values with the unknown on both sides, and inverse functions") {
    auto answer = [](const char* text) { return solve::solve(text).toString(); };
    CHECK(answer("abs(x - 1) = 2*x") == "x = 1 / 3");                   // x = -1 would make the right side negative
    CHECK(solve::solve("abs(x) = x").condition->toString() == "(x >= 0)");
    CHECK(solve::solve("x = abs(x)").condition->toString() == "(x >= 0)");
    CHECK(answer("asin(x) = pi/6") == "x = 1 / 2");
    CHECK(answer("asin(x) = 3") == "no solution");                      // 3 is outside the range of asin
    CHECK(answer("cosh(x) = 0") == "no solution");
    CHECK(solve::solve("sinh(x) = 1").is_exact());
    CHECK(solve::solve("exp(2*x) - 3*exp(x) + 2 = 0").points[0].values.at("x").numeric == 0);   // not 1e-16
    CHECK(answer("5 = 5") == "always true");
}
