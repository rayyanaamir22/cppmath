#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include "cppmath/algebra/expression.hpp"
#include "cppmath/algebra/polynomial.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/parse/Parser.hpp"

using namespace cppmath::algebra;
namespace core = cppmath::core;
using P = Polynomial<double>;
using Z = Polynomial<long long>;

namespace {
core::ExprPtr parse(const std::string& s) { return core::parse::Parser().parse(s); }
P poly(const std::string& s) { return from_expression(*parse(s), "x"); }
std::string collected(const std::string& s) { return collect(*parse(s), "x")->toString(); }

// Arithmetic mod 7: a user-defined field, to show the template needs nothing from double.
struct F7 {
    int v;
    explicit F7(int x = 0) : v(((x % 7) + 7) % 7) {}
    F7 operator+(F7 o) const { return F7(v + o.v); }
    F7 operator-(F7 o) const { return F7(v - o.v); }
    F7 operator*(F7 o) const { return F7(v * o.v); }
    F7 operator-() const { return F7(-v); }
    F7 operator/(F7 o) const { for (int k = 1; k < 7; ++k) if (o.v * k % 7 == 1) return F7(v * k); throw std::invalid_argument("1/0"); }
    bool operator==(F7 o) const { return v == o.v; }
};

Z random_poly(std::mt19937& rng) {
    std::vector<long long> c(rng() % 6);
    for (auto& k : c) k = static_cast<long long>(rng() % 19) - 9;
    return Z(c);
}

void check_roots(const P& p, std::vector<double> expected) {
    INFO("p = " << p.toString());
    auto roots = real_roots(p);
    REQUIRE(roots.size() == expected.size());
    for (std::size_t i = 0; i < roots.size(); ++i) CHECK(roots[i] == doctest::Approx(expected[i]).epsilon(1e-9));
}
}

TEST_CASE("construction, degree and coefficients") {
    CHECK(P().is_zero());
    CHECK(P().degree() == -1);
    CHECK(P{0, 0, 0} == P());                    // trailing zeros are dropped
    CHECK(P{1, 2, 0}.degree() == 1);
    CHECK(P{5}.degree() == 0);
    CHECK(P{1, 3, 1}.coefficient(1) == 3);
    CHECK(P{1, 3, 1}.coefficient(9) == 0);
    CHECK(P{1, 3, 4}.leading() == 4);
    CHECK_THROWS_AS(P().leading(), std::invalid_argument);
    CHECK(P::monomial(2, 3) == P{0, 0, 0, 2});
    CHECK(P::monomial(0, 3).is_zero());
    CHECK(P::x() == P{0, 1});
    CHECK(P::from_roots({1, 2}) == P{2, -3, 1});
    CHECK(P::from_roots({}) == P{1});
}

TEST_CASE("ring axioms on random integer polynomials") {
    std::mt19937 rng(1);
    for (int i = 0; i < 300; ++i) {
        Z a = random_poly(rng), b = random_poly(rng), c = random_poly(rng);
        CHECK(a + b == b + a);
        CHECK((a + b) + c == a + (b + c));
        CHECK(a * b == b * a);
        CHECK((a * b) * c == a * (b * c));
        CHECK(a * (b + c) == a * b + a * c);
        CHECK(a + Z() == a);
        CHECK(a * Z{1} == a);
        CHECK((a - a).is_zero());
        CHECK(a - b == a + (-b));
        CHECK(a.pow(3) == a * a * a);
        CHECK(a.pow(0) == Z{1});
        if (!a.is_zero() && !b.is_zero()) CHECK((a * b).degree() == a.degree() + b.degree());
        const long long t = static_cast<long long>(rng() % 7) - 3;
        CHECK((a * b)(t) == a(t) * b(t));         // evaluation is a homomorphism
        CHECK((a + b)(t) == a(t) + b(t));
        CHECK(a.compose(b)(t) == a(b(t)));
        CHECK((a * b).derivative() == a.derivative() * b + a * b.derivative());
    }
}

TEST_CASE("division with remainder and gcd over a finite field") {
    using Q = Polynomial<F7>;
    std::mt19937 rng(2);
    auto random = [&] {
        std::vector<F7> c;
        for (unsigned n = rng() % 6; n > 0; --n) c.push_back(F7(static_cast<int>(rng() % 7)));
        return Q(c);
    };
    for (int i = 0; i < 300; ++i) {
        Q a = random(), b = random(), k = random();
        if (b.is_zero()) { CHECK_THROWS_AS(a.divmod(b), std::invalid_argument); continue; }
        auto qr = a.divmod(b);
        CHECK(qr.first * b + qr.second == a);
        CHECK(qr.second.degree() < b.degree());
        if (!k.is_zero()) {
            Q g = gcd(a * k, b * k);              // a common factor divides the gcd
            CHECK((g % k).is_zero());
            CHECK(((a * k) % g).is_zero());
            CHECK(((b * k) % g).is_zero());
            CHECK(g.leading() == F7(1));
        }
    }
    CHECK(gcd(Q(), Q()).is_zero());
}

TEST_CASE("division and gcd with doubles") {
    auto qr = P{-1, 0, 0, 1}.divmod(P{-1, 1});    // (x^3 - 1) / (x - 1)
    CHECK(qr.first == P{1, 1, 1});
    CHECK(qr.second.is_zero());
    CHECK(P{1, 2}.divmod(P{0, 0, 1}).first.is_zero());
    CHECK(P{6, 4, 2}.monic() == P{3, 2, 1});
    CHECK(gcd(P::from_roots({1, 2}), P::from_roots({2, 3})) == P{-2, 1});

    // 0.1 and 0.3 aren't exact: rounding hides the common factor unless a tolerance is given
    P g = gcd(P::from_roots({0.1, 0.7, 5}), P::from_roots({0.3, 0.7, 9}), 1e-9);
    REQUIRE(g.degree() == 1);
    CHECK(g(0.7) == doctest::Approx(0.0));
    CHECK_THROWS_AS(gcd(P{1}, P{1}, -1.0), std::invalid_argument);
}

TEST_CASE("derivative and antiderivative") {
    CHECK(P{5, 3, 0, 2}.derivative() == P{3, 0, 6});
    CHECK(P{5}.derivative().is_zero());
    CHECK(P{3, 0, 6}.antiderivative(5) == P{5, 3, 0, 2});
    CHECK(P().antiderivative().is_zero());
}

TEST_CASE("text is canonical, parses back, and matches the expression's text") {
    CHECK(P().toString() == "0");
    CHECK(P{1, -3, 1}.toString() == "(((x ^ 2) - (3 * x)) + 1)");
    CHECK(P{0, -1}.toString() == "(-x)");
    CHECK(P{0, 0, -2.5}.toString("t") == "(-(2.5 * (t ^ 2)))");
    CHECK(Z{9007199254740993LL}.toString() == "9007199254740993");   // not rounded through double
    for (const P& p : {P(), P{1}, P{-1}, P{0, 1}, P{0, -1}, P{1, -3, 1}, P{0.1, 0, -1.0 / 3.0, 1e-20}, P{-4, 0, 0, 0, 2}}) {
        INFO(p.toString());
        CHECK(to_expression(p, "x")->toString() == p.toString());
        CHECK(poly(p.toString()) == p);
    }
    CHECK_THROWS_AS(to_expression(P{1}, "sin"), std::invalid_argument);
    CHECK_THROWS_AS(to_expression(P{std::numeric_limits<double>::infinity()}, "x"), std::invalid_argument);
}

TEST_CASE("from_expression") {
    CHECK(poly("x^2 + 3*x + 1") == P{1, 3, 1});
    CHECK(poly("(x + 1) * (x - 1)") == P{-1, 0, 1});
    CHECK(poly("(x + 1)^3") == P{1, 3, 3, 1});
    CHECK(poly("-(x - 2) / 4") == P{0.5, -0.25});
    CHECK(poly("x - x").is_zero());
    CHECK(poly("x ^ 0") == P{1});
    CHECK(poly("x ^ (1 + 1)") == P{0, 0, 1});
    CHECK(poly("pi * x").coefficient(1) == doctest::Approx(3.14159265358979));
    CHECK(poly("sum(i, 1, 3, i) * x") == P{0, 6});
    CHECK(poly("x + sum(x, 1, 3, x)") == P{6, 1});          // the bound x is not our x
    CHECK(poly("7") == P{7});
    for (const char* bad : {"sin(x)", "1 / x", "x ^ x", "x ^ 0.5", "x ^ (-1)", "2 ^ x", "x + y", "x ^ n", "abs(x)",
                            "sum(i, 1, 3, i * x)", "x / 0", "x + 1/0", "x ^ 1001", "x < 1", "[0, 1]"}) {
        INFO(bad);
        CHECK_THROWS_AS(poly(bad), std::invalid_argument);
    }
}

TEST_CASE("collect combines like terms, with symbolic coefficients") {
    CHECK(collected("x + x") == "(2 * x)");
    CHECK(collected("x * x") == "(x ^ 2)");
    CHECK(collected("x*x + 2*x*x - x^2") == "(2 * (x ^ 2))");
    CHECK(collected("(x + 1)^2") == "(((x ^ 2) + (2 * x)) + 1)");
    CHECK(collected("a*x + b*x") == "((a + b) * x)");
    CHECK(collected("(x + a) * (x - a)") == "((x ^ 2) - (a * a))");
    CHECK(collected("x - x") == "0");
    CHECK(collected("1 - x") == "((-x) + 1)");
    CHECK(collected("x / y + x / y") == "(((1 / y) + (1 / y)) * x)");
    CHECK(collected("(x^2 + a) / y") == "(((1 / y) * (x ^ 2)) + (a / y))");
    CHECK(collected("sin(a) * x + 2") == "((sin(a) * x) + 2)");
    CHECK_THROWS_AS(collected("sin(x)"), std::invalid_argument);
    CHECK_THROWS_AS(collected("x / (1 - 1)"), std::invalid_argument);

    for (const char* src : {"(x + a)^3 - x*(x - b)", "(2*x - a) * (a*x + 3) / b", "x*x*x - (x + 1)*(x - 1)*x", "-(a - x)^2"})
        for (double x : {-1.5, 0.0, 2.0}) {
            core::Environment<double> env;
            env.bind("x", x);
            env.bind("a", 0.7);
            env.bind("b", -2.0);
            auto e = parse(src);
            INFO(src << " at x = " << x);
            CHECK(core::evaluate_real(*collect(*e, "x"), env) == doctest::Approx(core::evaluate_real(*e, env)));
        }
}

TEST_CASE("polynomial and symbolic calculus agree") {
    for (const char* src : {"(x + 1)^4 - 3*x", "x*(x - 2)*(x + 5)", "7*x^5 - x/2"})
        CHECK(from_expression(*cppmath::calculus::differentiate(*parse(src), "x"), "x") == poly(src).derivative());
}

TEST_CASE("interpolation") {
    CHECK(interpolate<double>({}).is_zero());
    CHECK(interpolate<double>({{2, 5}}) == P{5});
    CHECK(interpolate<double>({{0, 1}, {1, 2}, {2, 5}}) == P{1, 0, 1});     // x^2 + 1
    CHECK_THROWS_AS(interpolate<double>({{1, 2}, {1, 3}}), std::invalid_argument);
    using Q = Polynomial<F7>;
    Q p{F7(3), F7(0), F7(5), F7(1)};
    std::vector<std::pair<F7, F7>> points;
    for (int i = 0; i < 4; ++i) points.emplace_back(F7(i), p(F7(i)));
    CHECK(interpolate(points) == p);                                         // exact in a finite field
}

TEST_CASE("real roots") {
    check_roots(P{5}, {});
    check_roots(P{-6, 2}, {3});
    check_roots(P{6, -5, 1}, {2, 3});
    check_roots(P{1, 0, 1}, {});
    check_roots(P{1, -2, 1}, {1});                                           // double root
    check_roots(P::from_roots({0.1, 0.1}), {0.1});                           // double root with rounding
    check_roots(P{0, 0, 1}, {0});
    check_roots(P{0, 3, 1}, {-3, 0});
    check_roots(P{1, 1e8, 1}, {-1e8, -1e-8});                                // naive formula loses the small root
    check_roots(P::from_roots({-2, 1, 3}), {-2, 1, 3});
    check_roots(P{-2, 0, 0, 1}, {std::cbrt(2.0)});
    check_roots(P{0, 0, 0, 1}, {0});
    check_roots(P{0, 0, 0, 0, 1}, {0});
    check_roots(P::from_roots({1, 1, 1, 1}), {1});
    check_roots(P::from_roots({1, 1, 2}), {1, 2});
    check_roots(P::from_roots({-1, 2, 2, 2, 4}), {-1, 2, 4});
    check_roots(P{1, 0, 0, 0, 1}, {});
    check_roots(P::from_roots({1, 2, 3, 4, 5, 6}).scaled(-3), {1, 2, 3, 4, 5, 6});
    check_roots(P::from_roots({-1000, 0.001, 1000}), {-1000, 0.001, 1000});
    check_roots(P{0, -1, 0, 1}, {-1, 0, 1});
    CHECK_THROWS_AS(real_roots(P()), std::invalid_argument);
    CHECK_THROWS_AS(real_roots(P{1, std::numeric_limits<double>::infinity()}), std::invalid_argument);

    std::mt19937 rng(3);                                                     // random, well-separated roots
    for (int i = 0; i < 200; ++i) {
        std::vector<double> r;
        double at = -4;
        for (unsigned n = 1 + rng() % 6; n > 0; --n) r.push_back(at += 0.3 + static_cast<double>(rng() % 1000) / 1000);
        check_roots(P::from_roots(r) * P{1, 0, 1}, r);                       // times x^2 + 1, which adds none
    }
}

TEST_CASE("evaluate_many: SIMD matches scalar for every leftover length") {
    std::mt19937 rng(4);
    std::uniform_real_distribution<double> u(-2, 2);
    for (std::size_t degree : {0u, 1u, 5u, 16u}) {
        std::vector<double> c(degree + 1);
        for (auto& k : c) k = u(rng);
        P p(c);
        for (std::size_t n = 0; n <= 35; ++n) {
            std::vector<double> xs(n);
            for (auto& x : xs) x = u(rng);
            auto fast = evaluate_many(p, xs, true), slow = evaluate_many(p, xs, false);
            REQUIRE(fast.size() == n);
            for (std::size_t i = 0; i < n; ++i) {
                CHECK(slow[i] == p(xs[i]));
                CHECK(std::fabs(fast[i] - slow[i]) <= 1e-9 * (1 + std::fabs(slow[i])));
            }
        }
    }
    CHECK(evaluate_many(P(), {1, 2, 3, 4, 5, 6, 7, 8, 9}) == std::vector<double>(9, 0.0));
}

TEST_CASE("polynomial_coefficients: symbolic coefficients, lowest degree first") {
    auto texts = [](const std::string& s) {
        std::vector<std::string> out;
        for (const auto& c : polynomial_coefficients(*parse(s), "x")) out.push_back(c->toString());
        return out;
    };
    CHECK(texts("a*x^2 + b*x + c") == std::vector<std::string>{"c", "b", "a"});
    CHECK(texts("(x + a)^2") == std::vector<std::string>{"(a * a)", "(a + a)", "1"});   // as simplify leaves them
    CHECK(texts("x*x/2 - x") == std::vector<std::string>{"0", "(-1)", "(1 / 2)"});
    CHECK(texts("sin(y)") == std::vector<std::string>{"sin(y)"});
    CHECK(texts("x - x").empty());                     // the zero polynomial
    CHECK_THROWS_AS(polynomial_coefficients(*parse("sin(x)"), "x"), std::invalid_argument);
    CHECK_THROWS_AS(polynomial_coefficients(*parse("1/x"), "x"), std::invalid_argument);
}
