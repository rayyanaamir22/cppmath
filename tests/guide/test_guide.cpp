// Every snippet of docs/guide/symbolic.md, with the output the guide claims. If this fails, fix the guide too.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/algebra/expression.hpp"
#include "cppmath/algebra/factor_rational.hpp"
#include "cppmath/algebra/irreducible.hpp"
#include "cppmath/algebra/roots.hpp"
#include "cppmath/api/api.hpp"
#include "cppmath/core/Steps.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/calculus/limit.hpp"
#include "cppmath/calculus/line_integral.hpp"
#include "cppmath/calculus/multivariable.hpp"
#include "cppmath/calculus/taylor.hpp"
#include "cppmath/calculus/integrate.hpp"
#include "cppmath/diffeq/pde_solve.hpp"
#include "cppmath/diffeq/existence.hpp"
#include "cppmath/diffeq/solve.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Complex.hpp"
#include "cppmath/core/ComplexInterpretation.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Rational.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/ValueInterpretation.hpp"
#include "cppmath/core/parse/ParseError.hpp"
#include "cppmath/core/parse/LatexParser.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include "cppmath/number_theory/factorization.hpp"
#include "cppmath/linalg/decomposition.hpp"
#include "cppmath/linalg/eigen.hpp"
#include "cppmath/linalg/svd.hpp"
#include "cppmath/linalg/interpretation.hpp"
#include "cppmath/solve/solve.hpp"

using namespace cppmath;
using namespace cppmath::core;

TEST_CASE("the guide's snippets") {
    parse::Parser parser;

    // 1. Parsing
    auto e = parser.parse("2x^2 - 3x + 1");
    CHECK(e->toString() == "(((2 * (x ^ 2)) - (3 * x)) + 1)");
    auto s = parser.parse("x in [0, 1) U {5} and A subset B", {{"A", Sort::Set()}, {"B", Sort::Set()}});
    CHECK(s->sort().name() == "Bool");
    CHECK_THROWS_AS(parser.parse("x + * 2"), parse::ParseError);
    for (const char* text : {"sum(i, 1, n, i^2)", "integral(t, 0, 1, t^2)", "lambda(x, x^2)", "∑(i, 1, 3, i) + π", "θ + x₁", "3(x + 1)"})
        CHECK_NOTHROW(parser.parse(text));

    // 2. Printing
    CHECK(pretty(*e) == "2 * x ^ 2 - 3 * x + 1");

    // 3. Building
    auto t = build::add(build::mul(build::num(2), build::var("x")), build::num(1));
    CHECK(t->toString() == "((2 * x) + 1)");
    CHECK(t->equals(*parser.parse("2*x + 1")));
    CHECK(free_variables(*parser.parse("sum(i, 1, n, i*x)")) == std::set<std::string>{"n", "x"});

    // 4. Evaluating
    Environment<double> env;
    env.bind("x", 3);
    CHECK(evaluate_real(*e, env) == 10);
    CHECK(evaluate_exact(*parser.parse("1/3 + 1/6")).toString() == "1/2");
    CHECK(evaluate_complex(*parser.parse("(1 + 2i)(3 - i)")) == std::complex<double>(5, 5));
    CHECK(parser.parse("sum(i, 1, 3, i)")->toString() == "sum(i, 1, 3, i)");   // i bound: the index
    CHECK(pretty(*simplify(*parser.parse("i^2"))) == "-1");
    Environment<Value> venv;
    venv.bind("x", Value::real(5));
    CHECK(evaluate_value(*parser.parse("x in [0, 1) U {5}"), venv).as_bool());
    CHECK(evaluate_value(*parser.parse("{t in {1, 2, 3, 4} | t > 2}")).toString() == "{3, 4}");
    auto m = parse::Parser(linalg::signature()).parse("[[1, 2], [3, 4]] * vec(1, 1)");
    const linalg::Vector v = linalg::as_vector(linalg::evaluate_linear(*m));
    CHECK(v[0] == 3);
    CHECK(v[1] == 7);
    CHECK(linalg::evaluate_linear(*parse::Parser(linalg::signature()).parse("det([[1, 2], [3, 4]])")).as_real() ==
          doctest::Approx(-2));
    const linalg::Vector sol = linalg::solve(linalg::Matrix<double>{{2, 1}, {1, 3}}, linalg::Vector{3, 5});
    CHECK(sol[0] == doctest::Approx(0.8));
    CHECK(sol[1] == doctest::Approx(1.4));
    CHECK(linalg::evaluate_linear(*parse::Parser(linalg::signature()).parse("exp([[0, 1], [0, 0]])")).toString() ==
          "[[1, 1], [0, 1]]");
    const auto eig = linalg::eigenvalues(linalg::Matrix<double>{{0, -1}, {1, 0}});
    CHECK(std::abs(eig[0] - std::complex<double>(0, 1)) < 1e-12);
    CHECK(std::abs(eig[1] - std::complex<double>(0, -1)) < 1e-12);
    const auto singular = linalg::svd(linalg::Matrix<double>{{1, 2}, {2, 4}});
    CHECK(singular.rank() == 1);
    CHECK(singular.sigma[0] == doctest::Approx(5));
    CHECK_THROWS_AS(evaluate_real(*parser.parse("1/0")), std::invalid_argument);
    CHECK_THROWS_AS(evaluate_real(*parser.parse("y")), std::out_of_range);

    // 5. Simplifying
    CHECK(pretty(*simplify(*parser.parse("0*y + x*1 + 2/4"))) == "x + 1 / 2");
    CHECK(pretty(*combine_like_terms(*parser.parse("x + 2*x*y + x - y*x"))) == "2 * x + x * y");
    CHECK(pretty(*rectangular(*parser.parse("(1 + 2i)(3 - i)"))) == "5 + 5 * i");
    CHECK(pretty(*rectangular(*parser.parse("exp(i*x) + exp(-i*x)"))) == "2 * cos(x)");
    CHECK(pretty(*euler(*parser.parse("exp(i*x)"))) == "cos(x) + i * sin(x)");
    CHECK(pretty(*simplify(*parser.parse("exp(i*pi)"))) == "-1");

    // 6. Substituting
    Substitution sub;
    sub.bind("x", *parser.parse("t + 1"));
    CHECK(pretty(*sub.apply(*e)) == "2 * (t + 1) ^ 2 - 3 * (t + 1) + 1");

    // 7. Differentiating
    CHECK(pretty(*calculus::differentiate(*parser.parse("x^3 * sin(x)"), "x")) == "3 * x ^ 2 * sin(x) + x ^ 3 * cos(x)");
    CHECK(pretty(*calculus::antiderivative(*parser.parse("x * exp(x)"), "x")) == "x * exp(x) - exp(x)");
    CHECK(pretty(*calculus::antiderivative(*parser.parse("2*x*cos(x^2)"), "x")) == "sin(x ^ 2)");
    CHECK(pretty(*calculus::differentiate(*parser.parse("integral(t, 0, x^2, sin(t))"), "x")) == "sin(x ^ 2) * (2 * x)");
    CHECK(pretty(*calculus::definite_integral(*parser.parse("sin(t)"), "t", *parser.parse("0"), *parser.parse("x")).value) == "1 - cos(x)");
    CHECK_THROWS_AS(calculus::antiderivative(*parser.parse("exp(x^2)"), "x"), std::invalid_argument);
    CHECK(calculus::differentiate(*parser.parse("x * y"), "x", {{"y", {"x"}}})->toString() == "(y + (x * diff(y, x)))");
    {
        calculus::ExpressionVector F;
        F.push_back(parser.parse("x^2 + y^2 - 4"));
        F.push_back(parser.parse("x * y - 1"));
        const calculus::ExpressionMatrix J = calculus::jacobian(F, {"x", "y"});
        CHECK(pretty(*J[0][0]) == "2 * x");
        CHECK(pretty(*J[0][1]) == "2 * y");
        CHECK(pretty(*J[1][0]) == "y");
        CHECK(pretty(*J[1][1]) == "x");
        CHECK(pretty(*calculus::definite_integral(*parser.parse("x * exp(-x)"), "x", *parser.parse("0"), *parser.parse("inf")).value) == "1");
        const auto gauss = calculus::definite_integral(*parser.parse("exp(-x^2)"), "x", *parser.parse("0"), *parser.parse("1"));
        CHECK_FALSE(gauss.exact);
        CHECK(gauss.numeric == doctest::Approx(0.746824132812427));
        CHECK(pretty(*calculus::laplacian(*parser.parse("x^2 - y^2"), {"x", "y"})) == "0");
        calculus::ExpressionVector G;
        G.push_back(parser.parse("2*x*y"));
        G.push_back(parser.parse("x^2 + 3*y^2"));
        calculus::Curve C{{}, "t", parser.parse("0"), parser.parse("1")};
        C.point.push_back(parser.parse("t^2"));
        C.point.push_back(parser.parse("2*t^3"));
        CHECK(pretty(*calculus::line_integral(G, {"x", "y"}, C).value) == "10");
        CHECK(pretty(*calculus::taylor(*parser.parse("exp(x)"), "x", *parser.parse("0"), 3)) == "1 + x + x ^ 2 / 2 + x ^ 3 / 6");
        CHECK(pretty(*calculus::taylor(*parser.parse("log(x)"), "x", *parser.parse("1"), 2)) == "x - 1 - (x - 1) ^ 2 / 2");
        const auto r = calculus::limit(*parser.parse("sin(x)/x"), "x", *parser.parse("0"));
        CHECK(pretty(*r.value) == "1");
        CHECK(r.method == "L'Hôpital's rule (1 time)");
        CHECK(pretty(*calculus::limit(*parser.parse("(1 + 1/x)^x"), "x", *parser.parse("inf")).value) == "e");
    }

    // 8. Polynomials
    auto p = algebra::from_expression(*parser.parse("(x - 1)*(x + 2)"), "x");
    CHECK(p.toString() == "(((x ^ 2) + x) - 2)");
    CHECK(algebra::real_roots(p) == std::vector<double>{-2, 1});
    CHECK(pretty(*algebra::collect(*parser.parse("a*x + b*x + x^2"), "x")) == "x ^ 2 + (a + b) * x");
    CHECK(algebra::factor_rational(algebra::to_rational_polynomial(*parser.parse("x^4 - 1"), "x")).factors.size() == 3);
    {
        const auto x2m2 = algebra::to_rational_polynomial(*parser.parse("x^2 - 2"), "x");
        CHECK(algebra::is_irreducible(x2m2, algebra::Over::Rationals));
        CHECK_FALSE(algebra::is_irreducible(x2m2, algebra::Over::Reals));
        const auto a = algebra::to_rational_polynomial(*parser.parse("x^2 - 1"), "x");
        const auto b = algebra::to_rational_polynomial(*parser.parse("x - 2"), "x");
        CHECK(algebra::coprime(a, b));
        const auto bz = algebra::extended_gcd(a, b);
        CHECK(bz.s * a + bz.t * b == bz.g);
    }
    {
        const auto f = algebra::factor_over_complex(algebra::Polynomial<double>({1, 0, 0, 1}));
        CHECK(f.degree() == 3);
        CHECK(f.roots[0].value.real() == doctest::Approx(-1));
        CHECK(f.roots[2].value.imag() == doctest::Approx(std::sqrt(3) / 2));
        const auto r = algebra::complex_roots(algebra::Polynomial<std::complex<double>>({{0, -1}, 0, 1}));
        REQUIRE(r.size() == 2);
        CHECK(r[1].value.real() == doctest::Approx(std::sqrt(2) / 2));
        CHECK(r[1].value.imag() == doctest::Approx(std::sqrt(2) / 2));
    }

    CHECK(number_theory::factorize(number_theory::BigInteger(360)).toString() == "2^3 * 3^2 * 5");
    CHECK(number_theory::power_part(number_theory::BigInteger(72), 2) == std::make_pair(number_theory::BigInteger(6), number_theory::BigInteger(2)));

    // 9. Solving
    CHECK(solve::solve("x^2 - x - 1 = 0").toString() == "x = (1 - sqrt(5)) / 2 or x = (1 + sqrt(5)) / 2");
    CHECK(solve::solve("2x + y = 1; x - y = 2").toString() == "x = 1, y = -1");
    CHECK(solve::solve("x^2 + 4 = 0").complexToString() == "x = -2i or x = 2i");
    CHECK(solve::solve("x^2 + 4 = 0").toString() == "no solution");
    {
        solve::SolveOptions over_c;
        over_c.domain = solve::Domain::Complex;
        CHECK(solve::solve("x^3 = 1", over_c).toString() == "x = 1 or x = -(1 / 2) - sqrt(3) / 2 * i or x = -(1 / 2) + sqrt(3) / 2 * i");
    }
    CHECK_THROWS_AS(solve::solve("x < 1"), std::invalid_argument);
    CHECK_THROWS_AS(solve::solve("x^2 + y^2 = 1; x = y"), std::invalid_argument);

    // 10. LaTeX
    parse::LatexParser tex;
    CHECK(tex.parse("\\frac{1}{x} = 5")->equals(*parser.parse("1/x = 5")));
    CHECK(latex(*parser.parse("sqrt(2)/2 + x^2")) == "\\frac{\\sqrt{2}}{2} + x^{2}");
    CHECK(solve::solve("\\frac{1}{x} = 5").toLatex() == "x = \\frac{1}{5}");
    const std::pair<const char*, const char*> table[] = {
        {"\\frac{a}{b} + a^{b} + \\sqrt{x} + \\sqrt[3]{x}", "a/b + a^b + sqrt(x) + x^(1/3)"},
        {"2x + xy + x(y+1)", "2*x + x*y + x*(y + 1)"},
        {"\\sin x + \\sin(x) + \\sin^2 x + \\ln x + e^{x} + sin x", "sin(x) + sin(x) + sin(x)^2 + log(x) + exp(x) + sin(x)"},
        {"\\left| x \\right| + n! + \\pi + \\infty", "abs(x) + n! + pi + inf"},
        {"\\sum_{i=1}^{n} i^2 + \\int_{0}^{1} t^2 \\, dt", "sum(i, 1, n, i^2) + integral(t, 0, 1, t^2)"},
        {"\\theta + x_1 + v_{max} + \\operatorname{rate}", "θ + x₁ + v_max + rate"},
        {"\\operatorname{if}(x > 0, 1, 2)", "if(x > 0, 1, 2)"},
    };
    for (const auto& row : table) CHECK(tex.parse(row.first)->equals(*parser.parse(row.second)));
    CHECK(solve::solve("x + y = 3 \\\\ x - y = 1").toString() == "x = 2, y = 1");
    CHECK(tex.parse("\\arcsin x + \\sin^{-1} x + \\arctan x")->equals(*parser.parse("asin(x) + asin(x) + atan(x)")));

    // 11. Parameters and identities
    CHECK(solve::solve("a^{x} = 1").toString() ==
          "if a != 1 and a != -1: x = 0; if a = 1: every value of x is a solution; if a = -1: x = 2 * k (k an integer)");
    CHECK(solve::solve("x^{2} = a").toString() ==
          "if a > 0: x = sqrt(a) or x = -sqrt(a); if a = 0: x = 0; if a < 0: no solution");
    solve::SolveOptions o;
    o.assumptions = {"a > 1"};
    CHECK(solve::solve("a^{x} = 1", o).toString() == "x = 0");
    CHECK(solve::solve("\\sin x = \\frac{1}{2}").toString() ==
          "x = pi / 6 + 2 * k * pi or x = 5 * pi / 6 + 2 * k * pi (k an integer)");
    CHECK(solve::solve("3 \\cdot 2^{x} - 3 = 0").toString() == "x = 0");
    CHECK(solve::solve("2^{x} = 8").toString() == "x = 3");
    CHECK(solve::solve("x^{2} + b x + 1 = 0").toString() ==
          "if b ^ 2 - 4 > 0: x = (-b - sqrt(b ^ 2 - 4)) / 2 or x = (sqrt(b ^ 2 - 4) - b) / 2; if b ^ 2 - 4 = 0: x = -(b / 2); "
          "if b ^ 2 - 4 < 0: no solution");
    CHECK(solve::solve("e^{2x} - 3e^{x} + 2 = 0").toString() == "x = 0 or x = log(2)");

    // 12. Differential equations
    CHECK(diffeq::solve_ode("y' = -2y; y(0) = 1").toString() == "y = exp(-(2 * x))");
    CHECK(diffeq::solve_ode("y'' + y = sin(x)").toString() == "y = C₁ * cos(x) + C₂ * sin(x) - 1 / 2 * x * cos(x)");
    CHECK(diffeq::solve_ode("y' = y^2").toString() == "y = -(1 / (x + C₁))");
    CHECK(diffeq::existence_uniqueness(diffeq::parse_problem("y' = sqrt(abs(y)); y(0) = 0")).verdict == diffeq::Verdict::Exists);
    CHECK(diffeq::solve_ode("\\frac{dy}{dx} = 3y \\\\ y(0) = 2").toLatex() == "y = 2e^{3x}");
    CHECK(diffeq::solve_ode("y'' = -sin(y); y(0) = 1; y'(0) = 0").form == diffeq::Form::Numeric);
    CHECK(diffeq::solve_pde("u_t = 2*u_xx; u(x, 0) = sin(pi*x); u(0, t) = 0; u(1, t) = 0").toString() ==
          "u = exp(-(2 * pi ^ 2 * t)) * sin(pi * x)");
    CHECK(diffeq::solve_pde("u_t + 3*u_x = 0; u(x, 0) = exp(-x^2)").toString() == "u = exp(-(x - 3 * t) ^ 2)");
    CHECK(*diffeq::solve_pde("u_t + u*u_x = 0; u(x, 0) = -x; x in [-1, 1]").shock_time == doctest::Approx(1));
    CHECK(diffeq::parse_pde("y*u_xx + u_yy = 0").pde.classify().type == diffeq::PdeType::Mixed);

    // 13. Steps, and one entry point
    core::StepLog log;
    solve::SolveOptions with_steps;
    with_steps.steps = &log;
    solve::solve("x^2 - 5x + 6 = 0", with_steps);
    CHECK(log.steps()[0].title == "Use the quadratic formula");
    CHECK(api::run("limit", "\\frac{\\sin x}{x}", api::parse_options("{\"point\": \"0\"}")).answer_latex == "1");
}


