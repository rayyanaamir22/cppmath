#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <stdexcept>
#include "cppmath/core/parse/ParseError.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include "cppmath/linalg/interpretation.hpp"

using namespace cppmath::linalg;
namespace core = cppmath::core;
using core::Value;

namespace {
const core::parse::SortDeclarations D = {{"A", matrix_sort()}, {"B", matrix_sort()}, {"u", vector_sort()}, {"v", vector_sort()}};
core::ExprPtr P(const std::string& s) { return core::parse::Parser(signature()).parse(s, D); }
Value V(const std::string& s, const core::Environment<Value>& env = {}) { return evaluate_linear(*P(s), env); }
std::string shown(const std::string& s) { return V(s).toString(); }
}

TEST_CASE("literals, text and sorts") {
    CHECK(P("vec(1, x, 3)")->sort() == vector_sort());
    CHECK(P("[[1, 2], [3, x + 1]]")->toString() == "[[1, 2], [3, (x + 1)]]");
    CHECK(P("[[1]]")->sort() == matrix_sort());
    CHECK(P("[1, 2]")->sort() == core::Sort::Set());              // a single bracket is still an interval
    CHECK(P("x in [0, 1) U {5}")->sort() == core::Sort::Bool());  // the standard vocabulary is still there
    CHECK(shown("[[1, -2], [0.5, 4]]") == "[[1, -2], [0.5, 4]]");
    CHECK(V(shown("[[1, -2], [0.5, 4]]")).equals(V("[[1, -2], [0.5, 4]]")));   // value text parses back
    CHECK(V(shown("vec(1, -2)")).equals(V("vec(1, -2)")));
    for (const char* bad : {"[[1, 2], 3]", "[[1, 2", "[[1, 2]", "[[]]", "[[1, 2) , [3, 4]]", "vec()", "[[vec(1)]]", "[[1, 2], (3, 4)]"}) {
        INFO(bad);
        CHECK_THROWS_AS(P(bad), core::parse::ParseError);
    }
    CHECK_THROWS_WITH(V("[[1, 2], [3]]"), doctest::Contains("different lengths"));
}

TEST_CASE("the meaning of * and + depends on the operands") {
    CHECK(shown("vec(1, 2) + vec(3, 4)") == "vec(4, 6)");
    CHECK(shown("vec(1, 2) - vec(3, 4)") == "vec(-2, -2)");
    CHECK(shown("-vec(1, 2)") == "vec(-1, -2)");
    CHECK(shown("2 * vec(1, 2)") == "vec(2, 4)");
    CHECK(shown("vec(1, 2) * 2") == "vec(2, 4)");
    CHECK(shown("2vec(1, 2)") == "vec(2, 4)");                    // an implicit product
    CHECK(shown("vec(1, 2) / 4") == "vec(0.25, 0.5)");
    CHECK(shown("[[1, 2], [3, 4]] * vec(5, 6)") == "vec(17, 39)");
    CHECK(shown("[[1, 2], [3, 4]] * [[0, 1], [1, 0]]") == "[[2, 1], [4, 3]]");
    CHECK(shown("[[1, 2], [3, 4]] + [[1, 1], [1, 1]] * 2") == "[[3, 4], [5, 6]]");
    CHECK(shown("[[1, 2]] - [[3, 4]] / 2") == "[[-0.5, 0]]");
    CHECK(shown("transpose([[1, 2, 3], [4, 5, 6]])") == "[[1, 4], [2, 5], [3, 6]]");
    CHECK(V("dot(vec(1, 2), vec(3, 4)) + 1").as_real() == 12);
    CHECK(V("norm(vec(3, 4))").as_real() == 5);
    CHECK(shown("cross(vec(1, 0, 0), vec(0, 1, 0))") == "vec(0, 0, 1)");
    CHECK(V("1 + 2 * 3").as_real() == 7);
    CHECK(V("[[1, 2]] = [[1, 2]] and vec(1) != vec(2)").as_bool());
    CHECK(V("det([[1, 2], [3, 4]])").as_real() == doctest::Approx(-2));
    CHECK(shown("inverse([[2, 0], [0, 4]])") == "[[0.5, 0], [0, 0.25]]");
    CHECK(shown("solve([[2, 0], [0, 4]], vec(1, 1))") == "vec(0.5, 0.25)");
    CHECK(V("det(inverse([[1, 2], [3, 4]]) * [[1, 2], [3, 4]])").as_real() == doctest::Approx(1));
    CHECK_THROWS_AS(V("inverse([[1, 2], [2, 4]])"), std::domain_error);
    CHECK(shown("exp([[0, 1], [0, 0]])") == "[[1, 1], [0, 1]]");
    CHECK(shown("sqrt([[4, 0], [0, 9]])") == "[[2, 0], [0, 3]]");
    CHECK(V("norm(log(exp([[0.5, 0], [0, 0.25]])) * vec(1, 1) - vec(0.5, 0.25)) < 1e-12").as_bool());
    CHECK(V("exp(0)").as_real() == 1);                                    // reals still mean the real function
    CHECK_THROWS_AS(V("log([[-1, 0], [0, 1]])"), std::domain_error);
    CHECK_THROWS_AS(V("det([[1, 2, 3]])"), std::invalid_argument);
}

TEST_CASE("ill-sorted text is rejected with a position; wrong sizes when evaluated") {
    for (const char* bad : {"A + u", "u * v", "u * A", "A + 1", "1 / A", "A = u", "dot(A, u)", "sin(u)", "A ^ 2"}) {
        INFO(bad);
        CHECK_THROWS_AS(P(bad), core::parse::ParseError);
    }
    CHECK_THROWS_WITH(P("A + u"), doctest::Contains("accepts (Matrix, Vector)"));
    for (const char* bad : {"vec(1) + vec(1, 2)", "[[1, 2]] + [[1], [2]]", "[[1, 2]] * vec(1)", "[[1, 2]] * [[1, 2]]",
                            "vec(1) / 0", "[[1]] / 0", "cross(vec(1), vec(2))"}) {
        INFO(bad);
        CHECK_THROWS_AS(V(bad), std::invalid_argument);
    }
}

TEST_CASE("algebraic laws, with variables") {
    core::Environment<Value> env;
    env.bind("A", V("[[1, 2], [3, 4]]"));
    env.bind("B", V("[[0, -1], [5, 2]]"));
    env.bind("u", V("vec(2, -3)"));
    env.bind("v", V("vec(1, 4)"));
    env.bind("k", Value::real(3));
    for (const char* law : {"(A * B) * u = A * (B * u)", "A * (u + v) = A * u + A * v", "(A + B) * u = A * u + B * u",
                            "k * (A * u) = (k * A) * u", "transpose(A * B) = transpose(B) * transpose(A)",
                            "dot(A * u, v) = dot(u, transpose(A) * v)", "A - A = 0 * A", "-(-A) = A", "k * A = A * k"}) {
        INFO(law);
        CHECK(V(law, env).as_bool());
    }
    CHECK_FALSE(V("A * B = B * A", env).as_bool());
    CHECK(V("sum(i, 1, 3, dot(i * u, v))", env).as_real() == -60);
    env.bind("A", V("u", env));
    CHECK_THROWS_WITH(V("A * u", env), doctest::Contains("expected a Matrix, got a Vector"));
}

TEST_CASE("round trip") {
    for (const char* s : {"[[1, x], [(y + 1), sin(x)]] * vec(x, y)", "-A * u + 2 * v / k", "[[dot(u, v)]]", "A = B or u != v"}) {
        auto e = P(s);
        CHECK(P(e->toString())->equals(*e));
    }
}
