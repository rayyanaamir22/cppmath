#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/core/Constant.hpp"
#include <cmath>
#include <random>
#include <stdexcept>
#include "cppmath/algebra/expression.hpp"
#include "cppmath/core/ComplexInterpretation.hpp"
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
            if (p.values.begin()->second.is_complex()) {   // a complex solution: put it back in over C
                core::Environment<std::complex<double>> cenv;
                for (const auto& kv : p.values) cenv.bind(kv.first, {kv.second.numeric, kv.second.imaginary});
                const auto value = p.values.begin()->second;
                CHECK(std::abs(core::evaluate_complex(*f, cenv)) <= 1e-9 * (1 + std::abs(std::complex<double>(value.numeric, value.imaginary))));
                if (value.is_exact()) {
                    core::Substitution sub;
                    for (const auto& kv : p.values) sub.bind(kv.first, *kv.second.exact);
                    CHECK(std::abs(core::evaluate_complex(*sub.apply(*f))) <= 1e-9);
                }
                continue;
            }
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
                core::Substitution integers;   // after the values, which contain them
                for (const auto& k : s.integers) integers.bind(k, core::Constant(0));
                const auto substituted = core::simplify(*integers.apply(*sub.apply(*f)));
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

    s = check("x^2 + 1 = 0");                                 // no real roots; the complex ones are reported
    CHECK(s.kind == Kind::None);
    CHECK(s.complexToString() == "x = -i or x = i");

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

    s = check("pi * x^2 + x = 1");                            // the quadratic formula, with a numeric discriminant
    REQUIRE(s.points.size() == 2);
    CHECK(s.is_exact());
    CHECK(s.points[1].values.at("x").numeric == doctest::Approx((-1 + std::sqrt(1 + 4 * M_PI)) / (2 * M_PI)));

    s = check("pi * x^3 + x = 1");                            // a real polynomial: numeric roots
    CHECK(s.points.size() == 1);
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

TEST_CASE("the quadratic formula, by the sign of the discriminant") {
    auto s = check("x^2 - 5x + 6 = 0");                       // factors, but a quadratic goes to the formula
    CHECK(s.toString() == "x = 2 or x = 3");
    CHECK(s.method == "exact: the quadratic formula");
    s = check("4x^2 - 4x + 1 = 0");                           // a zero discriminant: one double root
    REQUIRE(s.points.size() == 1);
    CHECK(s.toString() == "x = 1 / 2 (multiplicity 2)");
    s = check("x^2 + x + 1 = 0");                             // negative: the complex roots are reported
    CHECK(s.kind == Kind::None);
    REQUIRE(s.complex.size() == 2);
    CHECK(s.complex[1].numeric.imag() == doctest::Approx(std::sqrt(3) / 2));
    CHECK(s.complexToString() == "x = -(1 / 2) - (sqrt(3) / 2)*i or x = -(1 / 2) + (sqrt(3) / 2)*i");
    CHECK(s.complexToLatex() == "x = -\\frac{1}{2} - \\frac{\\sqrt{3}}{2}\\,i \\quad\\text{or}\\quad x = -\\frac{1}{2} + \\frac{\\sqrt{3}}{2}\\,i");

    std::mt19937 rng(25);   // random integer quadratics: the roots the formula gives make the equation 0
    for (int t = 0; t < 60; ++t) {
        const int a = 1 + static_cast<int>(rng() % 6), b = static_cast<int>(rng() % 21) - 10, c = static_cast<int>(rng() % 21) - 10;
        const std::string text = std::to_string(a) + "x^2 + " + std::to_string(b) + "x + " + std::to_string(c) + " = 0";
        if (b == 0) continue;
        s = check(text);
        const long long disc = 1LL * b * b - 4LL * a * c;
        INFO(text);
        CHECK(s.is_exact());
        CHECK(s.points.size() == (disc > 0 ? 2u : disc == 0 ? 1u : 0u));
        CHECK(s.complex.size() == (disc < 0 ? 2u : 0u));
    }
}

TEST_CASE("the quadratic formula with symbolic coefficients: cases on a and the discriminant") {
    auto s = solve::solve("a x^{2} + b x + c = 0");
    REQUIRE(s.kind == Kind::Cases);
    CHECK(s.cases.size() == 6);   // Δ > 0, Δ = 0, Δ < 0 with a ≠ 0; and b ≠ 0, b = c = 0, b = 0 ≠ c with a = 0
    CHECK(s.cases[0].condition->toString() == "((a != 0) and (((b ^ 2) - ((4 * a) * c)) > 0))");
    CHECK(s.cases[2].answer->kind == Kind::None);
    // the roots of the first case, at a = 1, b = -3, c = 2, are 1 and 2
    for (const auto& p : s.cases[0].answer->points) {
        core::Environment<double> env;
        env.bind("a", 1);
        env.bind("b", -3);
        env.bind("c", 2);
        const double x = core::evaluate_real(*p.values.at("x").exact, env);
        CHECK((x == doctest::Approx(1) || x == doctest::Approx(2)));
    }
    s = solve::solve("x^{2} + b x + 1 = 0");                  // a is a number: no case for a = 0
    CHECK(s.cases.size() == 3);
    s = check("x^2 - pi*x + 1 = 0");                          // a number for the discriminant: one case
    CHECK(s.toString() == "x = (pi - sqrt(pi ^ 2 - 4)) / 2 or x = (pi + sqrt(pi ^ 2 - 4)) / 2");
    s = check("x^2 + pi*x + 3 = 0");                          // negative: complex roots, exactly
    CHECK(s.kind == Kind::None);
    REQUIRE(s.complex.size() == 2);
    CHECK(s.complex[0].numeric.real() == doctest::Approx(-M_PI / 2));
}

TEST_CASE("the quadratic formula after a substitution") {
    auto s = check("36u^6 - 30u^3 + 6 = 0");                  // quadratic in u^3
    CHECK(s.toString() == "u = (1 / 3) ^ (1 / 3) or u = (1 / 2) ^ (1 / 3)");
    CHECK(s.complex.size() == 4);                             // degree 6: 2 real roots and 4 non-real
    s = check("x^4 - 4x^2 + 1 = 0");                          // irreducible over Q, so exact only by substituting
    CHECK(s.points.size() == 4);
    CHECK(s.is_exact());
    s = check("x^4 - 5x^2 + 4 = 0");
    CHECK(s.toString() == "x = -2 or x = -1 or x = 1 or x = 2");
    s = check("x^4 + 3x^2 + 2 = 0");                          // t = -1, -2: no real x, and the four roots ±i, ±√2 i
    CHECK(s.kind == Kind::None);
    CHECK(s.complex.size() == 4);

    CHECK(check("exp(2*x) - 3*exp(x) + 2 = 0").toString() == "x = 0 or x = log(2)");
    CHECK(check("e^{2x} + e^{x} - 6 = 0").toString() == "x = log(2)");        // e^x = -3 has no solution
    CHECK(check("4^x - 3*2^x + 2 = 0").toString() == "x = 0 or x = 1");      // 4^x = (2^x)^2
    CHECK(check("log(x)^2 - 3*log(x) + 2 = 0").toString() == "x = e or x = exp(2)");
    s = check("sin(x)^2 - sin(x) = 0");
    CHECK(s.toString() == "x = k * pi or x = pi / 2 + 2 * m * pi (k, m integers)");
    s = check("2*cos(x)^2 + cos(x) - 1 = 0");
    REQUIRE(s.points.size() == 3);
    CHECK(s.is_exact());
    CHECK(check("x - 3*sqrt(x) + 2 = 0").toString() == "x = 1 or x = 4");    // square roots: the radical method
}

TEST_CASE("complex solutions: all n roots of a degree-n polynomial, the real ones first") {
    solve::SolveOptions complex;
    complex.domain = solve::Domain::Complex;
    auto s = check("x^2 + 4 = 0", complex);
    CHECK(s.kind == Kind::Finite);
    CHECK(s.toString() == "x = -2 * i or x = 2 * i");
    CHECK(s.toLatex() == "x = -2i \\quad\\text{or}\\quad x = 2i");
    CHECK(s.complex.empty());                                  // they are solutions now, not a side list

    s = check("x^3 = 1", complex);                            // the cube roots of unity
    REQUIRE(s.points.size() == 3);
    CHECK_FALSE(s.points[0].values.at("x").is_complex());     // the real root first
    CHECK(s.toString() == "x = 1 or x = -(1 / 2) - sqrt(3) / 2 * i or x = -(1 / 2) + sqrt(3) / 2 * i");

    s = check("x^4 = 16", complex);
    CHECK(s.toString() == "x = -2 or x = 2 or x = -2 * i or x = 2 * i");
    s = check("x^5 - x - 1 = 0", complex);                    // numeric complex roots: still five in all
    CHECK(s.points.size() == 5);
    s = check("(x^2 + 1)^2 = 0", complex);                    // multiplicities count: 2 + 2 = degree 4
    REQUIRE(s.points.size() == 2);
    CHECK(s.points[0].values.at("x").multiplicity == 2);
    s = check("x^4 + x^2 + 1 = 0", complex);                  // t = x^2 would be complex: factored instead
    CHECK(s.points.size() == 4);
    CHECK(s.is_exact());
    s = check("x^2 + pi*x + 3 = 0", complex);                 // a numeric discriminant
    CHECK(s.points.size() == 2);
    s = check("x^2 - 5x + 6 = 0", complex);                   // real roots are unchanged
    CHECK(s.toString() == "x = 2 or x = 3");

    std::mt19937 rng(31);   // random integer polynomials: every root found, and each one makes the equation 0
    for (int t = 0; t < 40; ++t) {
        std::string text;
        const int degree = 2 + static_cast<int>(rng() % 4);
        for (int k = degree; k >= 0; --k) {
            const int c = k == degree ? 1 + static_cast<int>(rng() % 3) : static_cast<int>(rng() % 11) - 5;
            text += (text.empty() ? "" : " + ") + std::to_string(c) + "*x^" + std::to_string(k);
        }
        text += " = 0";
        s = check(text, complex);
        unsigned count = 0;
        for (const auto& p : s.points) count += p.values.at("x").multiplicity;
        INFO(text << " -> " << s.toString());
        if (s.kind == Kind::Finite) CHECK(count == static_cast<unsigned>(degree));
    }

    // a symbolic quadratic: its negative-discriminant case has the complex roots
    s = solve::solve("x^{2} + b x + 1 = 0", complex);
    REQUIRE(s.cases.size() == 3);
    CHECK(s.cases[2].answer->toString() == "x = -(b / 2) - sqrt(4 - b ^ 2) / 2 * i or x = -(b / 2) + sqrt(4 - b ^ 2) / 2 * i");
    // other equations are solved over the reals, and say so
    s = solve::solve("exp(x) = -1", complex);
    CHECK(s.kind == Kind::None);
    REQUIRE(s.notes.size() == 1);
    CHECK(s.notes[0].find("polynomial equations only") != std::string::npos);
}
