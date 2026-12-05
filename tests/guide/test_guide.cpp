// Every snippet of docs/guide/symbolic.md, with the output the guide claims. If this fails, fix the guide too.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/algebra/expression.hpp"
#include "cppmath/algebra/factor_rational.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Rational.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/ValueInterpretation.hpp"
#include "cppmath/core/parse/ParseError.hpp"
#include "cppmath/core/parse/Parser.hpp"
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
    Environment<Value> venv;
    venv.bind("x", Value::real(5));
    CHECK(evaluate_value(*parser.parse("x in [0, 1) U {5}"), venv).as_bool());
    CHECK(evaluate_value(*parser.parse("{t in {1, 2, 3, 4} | t > 2}")).toString() == "{3, 4}");
    auto m = parse::Parser(linalg::signature()).parse("[[1, 2], [3, 4]] * vec(1, 1)");
    const linalg::Vector v = linalg::as_vector(linalg::evaluate_linear(*m));
    CHECK(v[0] == 3);
    CHECK(v[1] == 7);
    CHECK_THROWS_AS(evaluate_real(*parser.parse("1/0")), std::invalid_argument);
    CHECK_THROWS_AS(evaluate_real(*parser.parse("y")), std::out_of_range);

    // 5. Simplifying
    CHECK(pretty(*simplify(*parser.parse("0*y + x*1 + 2/4"))) == "x + 1 / 2");
    CHECK(pretty(*combine_like_terms(*parser.parse("x + 2*x*y + x - y*x"))) == "2 * x + x * y");

    // 6. Substituting
    Substitution sub;
    sub.bind("x", *parser.parse("t + 1"));
    CHECK(pretty(*sub.apply(*e)) == "2 * (t + 1) ^ 2 - 3 * (t + 1) + 1");

    // 7. Differentiating
    CHECK(pretty(*calculus::differentiate(*parser.parse("x^3 * sin(x)"), "x")) == "3 * x ^ 2 * sin(x) + x ^ 3 * cos(x)");

    // 8. Polynomials
    auto p = algebra::from_expression(*parser.parse("(x - 1)*(x + 2)"), "x");
    CHECK(p.toString() == "(((x ^ 2) + x) - 2)");
    CHECK(algebra::real_roots(p) == std::vector<double>{-2, 1});
    CHECK(pretty(*algebra::collect(*parser.parse("a*x + b*x + x^2"), "x")) == "x ^ 2 + (a + b) * x");
    CHECK(algebra::factor_rational(algebra::to_rational_polynomial(*parser.parse("x^4 - 1"), "x")).factors.size() == 3);

    // 9. Solving
    CHECK(solve::solve("x^2 - x - 1 = 0").toString() == "x = (1 - sqrt(5)) / 2 or x = (1 + sqrt(5)) / 2");
    CHECK(solve::solve("2x + y = 1; x - y = 2").toString() == "x = 1, y = -1");
    CHECK_THROWS_AS(solve::solve("x < 1"), std::invalid_argument);
    CHECK_THROWS_AS(solve::solve("x^2 + y^2 = 1; x = y"), std::invalid_argument);
}
