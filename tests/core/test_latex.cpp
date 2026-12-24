// The LaTeX reader and printer: the same trees as the plain syntax, and a round trip on random expressions.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <random>
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/parse/LatexParser.hpp"
#include "cppmath/core/parse/ParseError.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include "random_expressions.hpp"

using namespace cppmath::core;

namespace {
const parse::SortDeclarations D = {{"A", Sort::Set()}, {"B", Sort::Set()}, {"p", Sort::Bool()}, {"q", Sort::Bool()}, {"f", Sort::Function()}};
ExprPtr L(const std::string& s) { return parse::LatexParser().parse(s, D); }
ExprPtr P(const std::string& s) { return parse::Parser().parse(s, D); }
std::size_t column(const std::string& s) {
    try { L(s); } catch (const parse::ParseError& e) { return e.span().column; }
    return 0;
}
}

TEST_CASE("LaTeX reads as the same trees as the plain syntax") {
    const std::pair<const char*, const char*> same[] = {
        {"\\frac{1}{x} = 5", "1/x = 5"},
        {"$$\\frac{1}{x} = 5$$", "1/x = 5"},
        {"\\[ x^{2} \\]", "x^2"},
        {"x^{2} - 3x + 1", "x^2 - 3*x + 1"},
        {"x^23", "x^2 * 3"},                                  // a single character is the script
        {"\\frac12", "1/2"},
        {"\\dfrac{a}{b} + \\tfrac{c}{d}", "a/b + c/d"},
        {"xy", "x*y"},                                        // letters are separate variables
        {"2\\sqrt{x}", "2*sqrt(x)"},
        {"\\sqrt[3]{x}", "x^(1/3)"},
        {"2 \\times 3 \\div 4 \\cdot 5", "2*3/4*5"},
        {"x(y + 1)", "x*(y + 1)"},
        {"\\sin x", "sin(x)"},
        {"\\sin 2x", "sin(2*x)"},
        {"\\sin x \\cos x", "sin(x)*cos(x)"},
        {"\\sin\\left(x\\right)^{2}", "sin(x)^2"},
        {"\\sin^2 x", "sin(x)^2"},
        {"sin(x) + cos x", "sin(x) + cos(x)"},               // function names without the backslash
        {"\\ln x + \\log x", "log(x) + log(x)"},
        {"\\log_{2} x", "log(x) / log(2)"},
        {"e^{x}", "exp(x)"},
        {"\\exp(x)", "exp(x)"},
        {"\\mathrm{e}^{x}", "e^x"},
        {"\\pi r^2", "pi*r^2"},
        {"\\infty", "inf"},
        {"\\left| x - 1 \\right|", "abs(x - 1)"},
        {"|x||y|", "abs(x)*abs(y)"},
        {"|A|", "cardinality(A)"},                            // the cardinality of a set
        {"n!", "n!"},
        {"-x^2", "-x^2"},
        {"x \\le 2 \\land y \\ne 3 \\lor \\lnot p", "x <= 2 and y != 3 or not p"},
        {"x \\ge 1 \\wedge x \\neq 2", "x >= 1 and x != 2"},
        {"x \\in [0, 1) \\cup \\{5\\}", "x in [0, 1) U {5}"},
        {"x \\in \\left(0, 1\\right]", "x in (0, 1]"},
        {"A \\cap B \\setminus A \\subseteq B", "(A ∩ B) \\ A subset B"},
        {"\\emptyset \\cup \\mathbb{R}", "∅ U ℝ"},
        {"\\{ t \\in \\{1, 2, 3\\} \\mid t > 1 \\}", "{t in {1, 2, 3} | t > 1}"},
        {"\\{\\}", "{}"},
        {"\\top \\lor \\bot", "true or false"},
        {"\\sum_{i=1}^{n} i^2 + 1", "sum(i, 1, n, i^2) + 1"},   // the body stops at +
        {"\\sum_{i=1}^{n} 2i \\cdot i", "sum(i, 1, n, 2*i*i)"},
        {"\\prod_{k=1}^{5} k", "prod(k, 1, 5, k)"},
        {"\\int_{0}^{1} x^2 + 1 \\, dx", "integral(x, 0, 1, x^2 + 1)"},
        {"\\int_0^\\pi \\sin t \\,dt", "integral(t, 0, pi, sin(t))"},
        {"\\int_{0}^{1} t \\mathrm{d}t", "integral(t, 0, 1, t)"},
        {"\\theta + \\alpha \\beta", "θ + α*β"},
        {"x_1 + x_{12} + v_{max} + \\theta_1", "x₁ + x₁₂ + v_max + θ₁"},
        {"\\operatorname{rate} \\cdot 2", "rate*2"},
        {"\\operatorname{if}(x > 0, 1, 2)", "if(x > 0, 1, 2)"},
        {"\\operatorname{forall}(x, A, x > 0)", "forall(x, A, x > 0)"},
        {"f(2)", "f(2)"},                                     // a declared Function is called
        {"x ≤ π", "x <= pi"},                                 // Unicode works too
        {"\\arcsin x + \\arccos(x) + \\arctan 2x", "asin(x) + acos(x) + atan(2*x)"},
        {"\\sin^{-1} x", "asin(x)"},                           // the inverse function, as textbooks write it
        {"\\frac{dy}{dx} + \\frac{d^{2}y}{dx^{2}} + \\frac{d^2 y}{d x^2}", "diff(y, x) + diff(y, x, x) + diff(y, x, x)"},
        {"\\frac{\\partial u}{\\partial t} = \\frac{\\partial^{2} u}{\\partial x^{2}}", "diff(u, t) = diff(u, x, x)"},
        {"\\frac{\\partial^{2} u}{\\partial x \\partial t}", "diff(u, x, t)"},
        {"\\frac{d}{2} + \\frac{dy}{2}", "d/2 + d*y/2"},             // not derivatives: only d over d-something is
        {"y' + y''", "y' + y''"},                               // primes are part of a name; diffeq reads them
        {"\\tan^{-1}\\left(\\frac{1}{2}\\right)", "atan(1/2)"},
    };
    for (const auto& c : same) {
        INFO(c.first);
        CHECK(L(c.first)->equals(*P(c.second)));
    }
}

TEST_CASE("sec, csc, cot and tanh are read as quotients") {
    for (const auto& c : std::vector<std::pair<const char*, const char*>>{
             {"\\sec x", "1/cos(x)"}, {"\\csc(2x)", "1/sin(2*x)"}, {"\\cot x", "cos(x)/sin(x)"},
             {"\\tanh x", "sinh(x)/cosh(x)"}, {"\\sec^{2} x", "(1/cos(x))^2"}})
        CHECK(parse::LatexParser().parse(c.first)->equals(*P(c.second)));
}

TEST_CASE("LaTeX errors are positioned") {
    CHECK(column("x + \\foo") == 5);                         // unknown command
    CHECK(column("\\frac{1}{x") == 11);                      // unclosed brace
    CHECK(column("\\int_0^1 x") == 11);                      // no differential
    CHECK(column("x^{2}^{3}") == 6);                         // double superscript
    CHECK(column("\\sin^{-2} x") == 5);                      // a negative power of a function is ambiguous
    CHECK(column("\\ln^{-1} x") == 4);                       // ln has no named inverse here
    CHECK(column("\\frac{d^{2}y}{dx}") == 1);                // the order doesn't match the variables
    CHECK(column("\\lambda + 1") == 1);                      // λ is the lambda binder
    CHECK(column("x_") == 3);                                // empty subscript
    CHECK(column("\\mathbb{Q}") == 1);
    CHECK(column("2 \\\\ 3") == 3);                          // a line break inside an expression
    CHECK(column("x + y \\cup A") > 0);                      // a sort error
}

TEST_CASE("auto-detection") {
    CHECK(parse::looks_like_latex("\\frac{1}{x} = 5"));
    CHECK(parse::looks_like_latex("x^{2} = 4"));
    CHECK(parse::looks_like_latex("x_{1} + 1"));
    CHECK_FALSE(parse::looks_like_latex("1/x = 5"));
    CHECK_FALSE(parse::looks_like_latex("x^2 - 1"));
    CHECK_FALSE(parse::looks_like_latex("A \\ B"));         // plain set difference
}

TEST_CASE("the LaTeX printer") {
    CHECK(latex(*P("1/x = 5")) == "\\frac{1}{x} = 5");
    CHECK(latex(*P("2*x^2 - 3*x + 1")) == "2x^{2} - 3x + 1");
    CHECK(latex(*P("3 * (1/2)")) == "3 \\cdot \\frac{1}{2}");   // not 3\frac{1}{2}, which reads as the mixed number 3½
    CHECK(latex(*P("2 * (x/3)")) == "2\\frac{x}{3}");
    CHECK(latex(*P("(x + 1)^2")) == "\\left(x + 1\\right)^{2}");
    CHECK(latex(*P("x*y")) == "x \\cdot y");
    CHECK(latex(*P("2*3")) == "2 \\cdot 3");
    CHECK(latex(*P("sqrt(2)/2")) == "\\frac{\\sqrt{2}}{2}");
    CHECK(latex(*P("sin(x)^2 + exp(x)")) == "\\sin\\left(x\\right)^{2} + e^{x}");
    CHECK(latex(*P("e^x")) == "\\mathrm{e}^{x}");
    CHECK(latex(*P("diff(y, x) + diff(y, x, x)")) == "\\frac{dy}{dx} + \\frac{d^{2}y}{dx^{2}}");
    CHECK(latex(*P("diff(u, x, x, t)")) == "\\frac{\\partial^{3} u}{\\partial x^{2} \\partial t}");
    CHECK(latex(*P("asin(x) + atan(1/2)")) == "\\arcsin\\left(x\\right) + \\arctan\\left(\\frac{1}{2}\\right)");
    CHECK(latex(*P("abs(x) <= pi")) == "\\left|x\\right| \\le \\pi");
    CHECK(latex(*P("sum(i, 1, n, i + 1) * 2")) == "\\left(\\sum_{i=1}^{n} \\left(i + 1\\right)\\right) \\cdot 2");
    CHECK(latex(*P("integral(t, 0, 1, t^2)")) == "\\int_{0}^{1} t^{2} \\, dt");
    CHECK(latex(*P("x in [0, 1) U {5}")) == "x \\in \\left[0, 1\\right) \\cup \\{5\\}");
    CHECK(latex(*P("θ₁ + v_max + rate + i_1")) == "\\theta_{1} + v_{max} + \\operatorname{rate} + \\operatorname{i\\_1}");
    CHECK(latex(*P("0.00001 + 100000000000000000000")) == "0.00001 + 100000000000000000000");
    CHECK(latex(*P("complement(A) = A")) == "\\operatorname{complement}\\left(A\\right) = A");
}

TEST_CASE("round trip: latex() reads back as the same tree, on random expressions") {
    std::mt19937 rng(11);
    const Sort sorts[] = {Sort::Real(), Sort::Bool(), Sort::Set(), Sort::Function()};
    for (int i = 0; i < 4000; ++i) {
        ExprPtr e = test_support::random_expr(rng, sorts[i % 4], 1 + i % 4);
        const std::string tex = latex(*e);
        INFO("tree:  " << e->toString());
        INFO("latex: " << tex);
        ExprPtr back;
        CHECK_NOTHROW(back = L(tex));
        if (back) CHECK(back->equals(*e));
    }
}

TEST_CASE("the imaginary unit in both syntaxes") {
    CHECK(P("3 + 2i")->toString() == "(3 + (2 * i))");
    CHECK(L("3 + 2i")->equals(*P("3 + 2*i")));
    CHECK(L("3 + 2\\mathrm{i}")->equals(*P("3 + 2*i")));
    CHECK(latex(*P("3 + 2*i")) == "3 + 2i");
    CHECK(latex(*P("i ^ 2")) == "i^{2}");
    // a sum indexed by i still sums over i
    CHECK(L("\\sum_{i=1}^{n} i^2")->equals(*P("sum(i, 1, n, i^2)")));
    CHECK(L("\\sum_{i=1}^{3} i \\cdot x")->equals(*P("sum(j, 1, 3, j * x)")));
    // a sum over i whose body holds the constant i reads back as written
    const auto e = P("sum(k, 1, 3, k * i)");
    CHECK(P(e->toString())->equals(*e));
    CHECK(L(latex(*e))->equals(*e));
}
