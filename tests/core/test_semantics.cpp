// Lazy operators, closures, quantifiers, integrals, set-builders, exact arithmetic, combining like terms.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <cmath>
#include <limits>
#include <stdexcept>
#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Lambda.hpp"
#include "cppmath/core/Rational.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/ValueInterpretation.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include "cppmath/sets/FiniteSet.hpp"
#include "cppmath/sets/IntervalSet.hpp"

using namespace cppmath::core;

namespace {
const parse::SortDeclarations D = {{"A", Sort::Set()}, {"B", Sort::Set()}, {"p", Sort::Bool()}, {"q", Sort::Bool()}, {"f", Sort::Function()}};
ExprPtr P(const std::string& s) { return parse::Parser().parse(s, D); }
Value V(const std::string& s, const Environment<Value>& env = {}) { return evaluate_value(*P(s), env); }
bool truth(const std::string& s) { return V(s).as_bool(); }
double real(const std::string& s, double x = 0) {
    Environment<double> env;
    env.bind("x", x);
    return evaluate_real(*P(s), env);
}
std::string simple(const std::string& s) { return simplify(*P(s))->toString(); }
std::string combined(const std::string& s) { return combine_like_terms(*P(s))->toString(); }
const double PI = 3.14159265358979323846;
}

TEST_CASE("if evaluates only the branch it needs") {
    CHECK(V("if(1 < 2, 10, 1/0)").as_real() == 10);
    CHECK(V("if(1 > 2, 1/0, 20)").as_real() == 20);
    CHECK_THROWS_AS(V("if(1 < 2, 1/0, 20)"), std::invalid_argument);
    CHECK(V("if(true, {1}, ℝ)").toString() == "{1}");
    CHECK(V("if(false, true, 1 < 0)").as_bool() == false);
    CHECK(V("sum(i, 1, 4, if(i > 2, i, 0))").as_real() == 7);
    CHECK(V("prod(i, -2, 2, if(i = 0, 1, 1/i))").as_real() == doctest::Approx(0.25));
    CHECK_THROWS_AS(evaluate_real(*P("if(1 < 2, 1, 2)")), std::out_of_range);      // reals alone have no truth values
}

TEST_CASE("factorial") {
    CHECK(real("5!") == 120);
    CHECK(real("0!") == 1);
    CHECK(real("3!!") == 720);
    CHECK(real("170!") == doctest::Approx(std::tgamma(171.0)).epsilon(1e-12));
    for (const char* bad : {"(-1)!", "2.5!", "171!", "inf!"}) CHECK_THROWS_AS(real(bad), std::invalid_argument);
}

TEST_CASE("integrals against closed forms") {
    CHECK(real("integral(t, 0, 1, t^2)") == doctest::Approx(1.0 / 3).epsilon(1e-12));
    CHECK(real("integral(t, 0, pi, sin(t))") == doctest::Approx(2.0).epsilon(1e-12));
    CHECK(real("integral(t, 1, e, 1/t)") == doctest::Approx(1.0).epsilon(1e-12));
    CHECK(real("integral(t, 1, 0, t^2)") == doctest::Approx(-1.0 / 3).epsilon(1e-12));
    CHECK(real("integral(t, 2, 2, 1/0)") == 0);
    CHECK(real("integral(t, 0, 1, sqrt(t))") == doctest::Approx(2.0 / 3).epsilon(1e-10));       // infinite slope at 0
    CHECK(real("integral(t, 0, 1, 1/sqrt(t))") == doctest::Approx(2.0).epsilon(1e-8));          // integrable singularity
    CHECK(real("integral(t, -1, 1, abs(t - 0.3))") == doctest::Approx(0.5 * (1.69 + 0.49)).epsilon(1e-10));
    CHECK(real("integral(t, -8, 8, exp(-t^2))") == doctest::Approx(std::sqrt(PI)).epsilon(1e-10));
    CHECK(real("integral(t, 0, 100, sin(t)^2)") == doctest::Approx(50 - std::sin(200.0) / 4).epsilon(1e-9));
    CHECK(real("integral(s, 0, 1, integral(t, 0, s, s*t))") == doctest::Approx(1.0 / 8).epsilon(1e-10));
    CHECK(real("integral(t, 0, x, t)", 3) == doctest::Approx(4.5).epsilon(1e-12));
    CHECK(V("integral(t, 0, 2, if(t < 1, 0, 1))").as_real() == doctest::Approx(1.0).epsilon(1e-9));
    for (const char* bad : {"integral(t, 0, 1, 1/t)", "integral(t, -1, 1, 1/t^2)", "integral(t, 0, inf, exp(-t))", "integral(t, 0, 1, log(t - 2))"}) {
        INFO(bad);
        CHECK_THROWS_AS(real(bad), std::invalid_argument);
    }
}

TEST_CASE("derivatives of integrals and conditionals agree with numerical ones") {
    auto value = [](const Expression& e, double x) {
        Environment<Value> env;
        env.bind("x", Value::real(x));
        return evaluate_value(e, env).as_real();
    };
    for (const char* src : {"integral(t, 0, x, t^2)", "integral(t, x, x^2, sin(t) * x)", "integral(t, 0, 1, exp(x*t))",
                            "integral(x, 0, x, x^2)", "x * integral(t, 1, 2 + x, t / x)", "if(x < 1, x^2, 2*x)",
                            "sum(i, 1, 3, integral(t, 0, x, t^i))", "integral(t, 0, x, integral(s, 0, t, s*x))"})
        for (double x : {0.6, 1.7}) {
            INFO(src << " at " << x);
            auto f = P(src);
            auto d = cppmath::calculus::differentiate(*f, "x");
            const double h = 1e-5;
            CHECK(value(*d, x) == doctest::Approx((value(*f, x + h) - value(*f, x - h)) / (2 * h)).epsilon(1e-5));
        }
    // the substituted bound must not be captured by a binder inside the integrand
    auto d = cppmath::calculus::differentiate(*P("integral(t, 0, x, sum(x, 1, 3, x*t))"), "x");
    CHECK(value(*d, 2) == doctest::Approx(12.0));
    CHECK(cppmath::calculus::differentiate(*P("integral(t, 0, x, t^2)"), "x")->toString() == "(x ^ 2)");
    CHECK_THROWS_AS(cppmath::calculus::differentiate(*P("x!"), "x"), std::invalid_argument);
}

TEST_CASE("quantifiers over finite sets") {
    CHECK(truth("forall(x, {1, 2, 3}, x > 0)"));
    CHECK_FALSE(truth("forall(x, {1, -2, 3}, x > 0)"));
    CHECK(truth("exists(x, {1, 2, 3}, x^2 = 4)"));
    CHECK_FALSE(truth("exists(x, {1, 2, 3}, x = 5)"));
    CHECK(truth("forall(x, ∅, false)"));
    CHECK_FALSE(truth("exists(x, ∅, true)"));
    CHECK(truth("forall(x, {1, 2, 3}, exists(y, {1, 2, 3}, x + y = 4))"));
    CHECK_FALSE(truth("exists(y, {1, 2, 3}, forall(x, {1, 2, 3}, x + y = 4))"));
    CHECK(truth("forall(x, {1, 2, 9} ∩ [0, 5], x < 3)"));       // visibly finite
    CHECK(truth("exists(x, [2, 2], x = 2)"));
    CHECK(truth("forall(x, {1, 0}, x = 1 or 1/(x - 1) < 0)"));   // short-circuits
    CHECK_FALSE(truth("forall(x, {1, 2}, x > 5 and 1/0 = 1)"));
    CHECK_THROWS_WITH(truth("forall(x, [0, 1], x >= 0)"), doctest::Contains("infinite set [0, 1]"));
    CHECK_THROWS_AS(truth("exists(x, ℝ, x = 0)"), std::invalid_argument);
}

TEST_CASE("set-builder: finite domains are listed, infinite ones tested on demand") {
    CHECK(V("{x in {1, 2, 3, 4} | x > 2}").as_set().equals(cppmath::sets::FiniteSet({3, 4})));
    CHECK(truth("{x in {1, 2, 3, 4} | exists(y, {1, 2}, x = 2*y)} = {2, 4}"));
    CHECK(truth("0.5 in {x in [0, 1] | x < 0.6}"));
    CHECK_FALSE(truth("0.7 in {x in [0, 1] | x < 0.6}"));
    CHECK_FALSE(truth("-1 in {x in [0, 1] | x < 0.6}"));
    CHECK(truth("0.7 in complement({x in [0, 1] | x < 0.6})"));
    CHECK(truth("5 in complement({x in [0, 1] | x < 0.6})"));
    CHECK_FALSE(truth("0.5 in complement({x in [0, 1] | x < 0.6})"));
    CHECK(truth("3 in {x in ℝ | x > 2} ∩ {1, 3}"));
    CHECK(truth("{1, 3} ∩ {x in ℝ | x > 2} subset {3}"));
    CHECK(V("{x in [0, 1] | x < 0.6}").toString() == "{x in [0, 1] | (x < 0.6)}");
    CHECK_THROWS_AS(truth("{x in ℝ | x > 2} subset [0, 1]"), std::invalid_argument);
    CHECK_THROWS_AS(V("cardinality({x in ℝ | x > 2})"), std::invalid_argument);

    // the set remembers the variables it was built with, even after they are gone or rebound
    Value s = Value::boolean(false);
    {
        Environment<Value> env;
        env.bind("a", Value::real(2));
        s = V("{x in ℝ | x > a}", env);
        env.bind("a", Value::real(100));
    }
    CHECK(s.as_set().contains(3));
    CHECK_FALSE(s.as_set().contains(1));
}

TEST_CASE("functions are values that remember their scope") {
    CHECK(V("apply(lambda(x, x^2 + 1), 3)").as_real() == 10);
    Environment<Value> env;
    env.bind("a", Value::real(10));
    env.bind("f", V("lambda(x, x + a)", env));
    env.bind("a", Value::real(1000));
    CHECK(V("f(5)", env).as_real() == 15);                                        // the a it was created with
    CHECK(V("sum(i, 1, 3, f(i))", env).as_real() == 36);
    CHECK(V("integral(t, 0, 2, f(t))", env).as_real() == doctest::Approx(22.0));
    CHECK(V("sum(i, 1, 3, apply(lambda(x, x*i), 2))").as_real() == 12);
    CHECK(env.lookup("f").toString() == "lambda(x, (x + a))");
    CHECK(env.lookup("f").equals(env.lookup("f")));
    CHECK_FALSE(V("lambda(x, x)").equals(V("lambda(x, x)")));                     // not decidable, so by identity
    CHECK(env.lookup("f").sort() == Sort::Function());
    env.bind("f", Value::real(3));
    CHECK_THROWS_WITH(V("f(5)", env), doctest::Contains("expected a Function, got a Real"));
    CHECK_THROWS_AS(Value::object(nullptr), std::invalid_argument);

    for (const char* src : {"apply(lambda(x, x*x - x), a)", "apply(lambda(x, sum(i, 1, 3, i*x)), a + 1)",
                            "apply(lambda(x, apply(lambda(y, x - y), x*x)), a)"})   // reducing keeps the value
        CHECK(V(src, env).as_real() == doctest::Approx(evaluate_value(*beta_reduce(*P(src)), env).as_real()));
}

TEST_CASE("difference, subset and cardinality") {
    CHECK(truth("{1, 2, 3} \\ {2} = {1, 3}"));
    CHECK(V("[0, 5] \\ (1, 2)").toString() == "([0, 1] U [2, 5])");
    CHECK(V("[0, 5] \\ {1, 2}").toString() == "(([0, 1) U (1, 2)) U (2, 5])");
    CHECK(truth("[0, 1] \\ [0, 1] = ∅"));
    CHECK(truth("{1, 2} subset [0, 5]"));
    CHECK(truth("[1, 2) ⊆ [1, 2]"));
    CHECK_FALSE(truth("[1, 2] ⊆ [1, 2)"));
    CHECK(truth("∅ subset {1}"));
    CHECK(truth("[0, 2] subset [0, 1] U (1, 3)"));
    CHECK_FALSE(truth("[0, 2] subset [0, 1) U (1, 3)"));
    CHECK(V("cardinality({1, 2, 2, 5})").as_real() == 3);
    CHECK(V("cardinality(∅)").as_real() == 0);
    CHECK(V("cardinality([1, 1])").as_real() == 1);
    CHECK(truth("cardinality((0, 1)) = inf"));
}

TEST_CASE("Rational") {
    CHECK(Rational(6, -4).toString() == "-3/2");
    CHECK(Rational(0, -5) == Rational(0));
    CHECK(Rational(1, 3) + Rational(1, 6) == Rational(1, 2));
    CHECK(Rational(1, 2) - Rational(3, 4) == Rational(-1, 4));
    CHECK(Rational(2, 3) * Rational(9, 4) == Rational(3, 2));
    CHECK(Rational(2, 3) / Rational(-4, 3) == Rational(-1, 2));
    CHECK(Rational(2, 3).pow(-2) == Rational(9, 4));
    CHECK(Rational(0).pow(0) == Rational(1));
    CHECK(Rational(-1, 2) < Rational(1, 3));
    CHECK_FALSE(Rational(1, 3) < Rational(1, 3));
    CHECK(Rational::from_decimal(0.1) == Rational(1, 10));
    CHECK(Rational::from_decimal(-2.75) == Rational(-11, 4));
    CHECK(Rational::from_decimal(1e-7) == Rational(1, 10000000));
    CHECK(Rational::from_decimal(1e18) == Rational(1000000000000000000LL));
    CHECK_THROWS_AS(Rational(1, 0), std::invalid_argument);
    CHECK_THROWS_AS(Rational(1) / Rational(0), std::invalid_argument);
    CHECK_THROWS_AS(Rational(0).pow(-1), std::invalid_argument);
    CHECK_THROWS_AS(Rational(std::numeric_limits<long long>::max()) + Rational(1), std::out_of_range);
    CHECK_THROWS_AS(Rational{std::numeric_limits<long long>::min()}, std::out_of_range);
    CHECK_THROWS_AS(Rational(10).pow(19), std::out_of_range);
    CHECK_THROWS_AS(Rational::from_decimal(1e300), std::out_of_range);
    CHECK_THROWS_AS(Rational::from_decimal(1e-300), std::out_of_range);
    CHECK_THROWS_AS(Rational::from_decimal(std::numeric_limits<double>::infinity()), std::invalid_argument);
}

TEST_CASE("exact evaluation") {
    auto exact = [](const char* s) { return evaluate_exact(*P(s)).toString(); };
    CHECK(exact("1/3 + 1/6") == "1/2");
    CHECK(exact("0.1 + 0.2") == "3/10");                 // not 0.30000000000000004
    CHECK(exact("(2/3)^(-2) - 4!") == "-87/4");
    CHECK(exact("sum(i, 1, 10, 1/i)") == "7381/2520");
    CHECK(exact("prod(i, 2, 5, 1 - 1/i)") == "1/5");
    CHECK(exact("abs(-1/2)") == "1/2");
    CHECK_THROWS_AS(exact("1/0"), std::invalid_argument);
    CHECK_THROWS_AS(exact("2^0.5"), std::invalid_argument);
    CHECK_THROWS_AS(exact("21!"), std::out_of_range);
    CHECK_THROWS_AS(exact("sin(1)"), std::out_of_range);
    CHECK_THROWS_AS(exact("sum(i, 0.5, 2, i)"), std::invalid_argument);
    Environment<Rational> env;
    env.bind("x", Rational(1, 3));
    CHECK(evaluate_exact(*P("3x + x^2"), env) == Rational(10, 9));
}

TEST_CASE("simplify: exact fractions") {
    CHECK(simple("1/3 + 1/6") == "(1 / 2)");
    CHECK(simple("1/2 + 1/2") == "1");
    CHECK(simple("4/6") == "(2 / 3)");
    CHECK(simple("2/3 - 1") == "(-(1 / 3))");
    CHECK(simple("(-1/3) * (3/4)") == "(-(1 / 4))");
    CHECK(simple("(1/2) / (3/4)") == "(2 / 3)");
    CHECK(simple("3 * (1/3) * x") == "x");
    CHECK(simple("1/3") == "(1 / 3)");
    CHECK(simple("1/0 + 1/2") == "((1 / 0) + (1 / 2))");
    CHECK(simple("0.1 + 0.2") == "0.30000000000000004");   // decimals keep floating-point folding
    CHECK(simple("x/x") == "1");
    CHECK(simple("0/0") == "(0 / 0)");
    CHECK(simple("1/9007199254740993 + 1/9007199254740881") != "0");
}

TEST_CASE("simplify: logic, sets and conditionals") {
    CHECK(simple("p and true") == "p");
    CHECK(simple("false and p") == "false");
    CHECK(simple("p or true") == "true");
    CHECK(simple("false or p") == "p");
    CHECK(simple("p and p") == "p");
    CHECK(simple("not not p") == "p");
    CHECK(simple("not (true and false)") == "true");
    CHECK(simple("A U ∅") == "A");
    CHECK(simple("ℝ U A") == "ℝ");
    CHECK(simple("A ∩ ℝ") == "A");
    CHECK(simple("∅ ∩ A") == "∅");
    CHECK(simple("A ∩ A U A") == "A");
    CHECK(simple("complement(complement(A))") == "A");
    CHECK(simple("complement(∅) \\ ∅") == "ℝ");
    CHECK(simple("A \\ A") == "∅");
    CHECK(simple("if(true, x + 0, y)") == "x");
    CHECK(simple("if(p, A, A U ∅)") == "A");
    CHECK(simple("{t in A U ∅ | p and true}") == "{t in A | p}");
    CHECK(simple("integral(t, 0, x, 0*t)") == "0");
}

TEST_CASE("simplify keeps truth values on every assignment") {
    for (const char* src : {"(p and true) or (q and not not p)", "not (p or false) and (q or q)", "if(p and p, q, q)",
                            "if(p, q, not q) or (false and p)", "p and not p or q", "(p or q) and (p or q)"})
        for (bool p : {false, true})
            for (bool q : {false, true}) {
                Environment<Value> env;
                env.bind("p", Value::boolean(p));
                env.bind("q", Value::boolean(q));
                auto e = P(src);
                INFO(src);
                CHECK(evaluate_value(*simplify(*e), env).as_bool() == evaluate_value(*e, env).as_bool());
            }
}

TEST_CASE("combine_like_terms") {
    CHECK(combined("x + x") == "(2 * x)");
    CHECK(combined("x * x") == "(x ^ 2)");
    CHECK(combined("3x + 2 - x + 5") == "((2 * x) + 7)");
    CHECK(combined("x*y + y*x") == "(2 * (x * y))");         // factor order does not matter
    CHECK(combined("2*x*y - x*y") == "(x * y)");
    CHECK(combined("x - x") == "0");
    CHECK(combined("x/2 + x/3") == "((5 / 6) * x)");
    CHECK(combined("0.5*x + 0.5*x") == "x");
    CHECK(combined("x^2 * x^3 * 4") == "(4 * (x ^ 5))");
    CHECK(combined("x * x^(-1)") == "1");
    CHECK(combined("(x + 1) * (x + 1)") == "((x + 1) ^ 2)");
    CHECK(combined("-x - x") == "(-(2 * x))");
    CHECK(combined("sin(x + x) + sin(2*x)") == "(2 * sin((2 * x)))");
    CHECK(combined("sum(i, 1, 3, i + i) + sum(j, 1, 3, 2*j)") == "(2 * sum(i, 1, 3, (2 * i)))");
    CHECK(combined("x - (y - x)") == "((2 * x) - y)");
    CHECK(combined("pi + pi") == "(2 * pi)");

    for (const char* src : {"x*x*3 - 2*x^2 + x", "(x - y)*(x - y)*2 - x/4 + 3/4", "-(x - 2*(y - x)) + 0.1*x", "x*y/3 - 2*x*y + 7",
                            "2^x * x * x - sin(y)*x + x*sin(y)", "(x + x)^2 / 5 - (2*x)^2"})
        for (double x : {-1.3, 0.4, 2.0}) {
            INFO(src << " at x = " << x);
            Environment<double> env;
            env.bind("x", x);
            env.bind("y", 0.7);
            auto e = P(src);
            auto c = combine_like_terms(*e);
            CHECK(evaluate_real(*c, env) == doctest::Approx(evaluate_real(*e, env)).epsilon(1e-9));
            CHECK(combine_like_terms(*c)->toString() == c->toString());
        }
}

TEST_CASE("environments flatten to what they can see") {
    Environment<double> outer;
    outer.bind("a", 1);
    outer.bind("b", 2);
    Environment<double> inner(&outer);
    inner.bind("b", 3);
    auto flat = inner.flattened();
    outer.bind("a", 100);
    CHECK(flat.lookup("a") == 1);
    CHECK(flat.lookup("b") == 3);
}
