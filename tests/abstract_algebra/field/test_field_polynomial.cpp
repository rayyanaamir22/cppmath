#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <memory>
#include <random>
#include <stdexcept>
#include "cppmath/abstract_algebra/field/FieldCoefficients.hpp"

using namespace cppmath::abstract_algebra::example;
using namespace cppmath::algebra;
using P = FiniteFieldPolynomial;
using E = FiniteFieldElement;

namespace {
FiniteFieldCoefficients ring(int p) { return FiniteFieldCoefficients(std::make_shared<FiniteField>(p)); }
P poly(const FiniteFieldCoefficients& f, const std::vector<int>& c) {
    std::vector<E> v;
    for (int k : c) v.push_back(f.integer(k));
    return P(v, f);
}
}

TEST_CASE("polynomials over F_p: ring axioms, division and gcd") {
    for (int p : {2, 3, 7, 101}) {
        auto f = ring(p);
        std::mt19937 rng(1);
        auto random = [&] {
            std::vector<int> c(rng() % 6);
            for (int& k : c) k = static_cast<int>(rng() % 1000);
            return poly(f, c);
        };
        for (int i = 0; i < 100; ++i) {
            P a = random(), b = random(), c = random();
            CHECK(a + b == b + a);
            CHECK(a * b == b * a);
            CHECK((a * b) * c == a * (b * c));
            CHECK(a * (b + c) == a * b + a * c);
            CHECK((a - a).is_zero());
            CHECK(a + P::zero(f) == a);
            CHECK(a.pow(0) == P::constant(f.one(), f));
            CHECK((a * b).derivative() == a.derivative() * b + a * b.derivative());
            const E t = f.integer(static_cast<int>(rng() % 1000));
            CHECK((a * b)(t).equals(f.mul(a(t), b(t))));
            CHECK(a.compose(b)(t).equals(a(b(t))));
            if (b.is_zero()) { CHECK_THROWS_AS(a.divmod(b), std::invalid_argument); continue; }
            auto qr = a.divmod(b);
            CHECK(qr.first * b + qr.second == a);
            CHECK(qr.second.degree() < b.degree());
            P g = gcd(a, b);
            CHECK((a % g).is_zero());
            CHECK((b % g).is_zero());
            CHECK(g.leading().equals(f.one()));
        }
    }
}

TEST_CASE("polynomials over F_p: arithmetic that only holds in F_p") {
    auto f = ring(5);
    CHECK(poly(f, {1, 1}).pow(5) == poly(f, {1, 0, 0, 0, 0, 1}));            // (x + 1)^5 = x^5 + 1
    CHECK(P::monomial(f.one(), 5, f).derivative().is_zero());
    CHECK(poly(f, {3, 10}).degree() == 0);                                   // 10 = 0
    CHECK(poly(f, {7}) == poly(f, {2}));
    P all = P::from_roots(FiniteField(5).elements(), f);                     // every element: x^5 - x
    CHECK(all == P::monomial(f.one(), 5, f) - P::x(f));

    std::vector<std::pair<E, E>> points;
    P cubic = poly(f, {3, 0, 2, 1});
    for (int i = 0; i < 4; ++i) points.emplace_back(f.integer(i), cubic(f.integer(i)));
    CHECK(interpolate(points, f) == cubic);
}

TEST_CASE("a polynomial carries its field") {
    auto f5 = ring(5), f7 = ring(7);
    CHECK(P::zero(f5).coefficient(3).parent_structure()->modulus() == 5);    // even zero knows
    CHECK(P::zero(f5) != P::zero(f7));
    CHECK(poly(f5, {1}) == poly(ring(5), {1}));                              // the same field, built twice
    CHECK_THROWS_AS(poly(f5, {1, 1}) + poly(f7, {1, 1}), std::invalid_argument);
    CHECK_THROWS_AS(poly(f5, {1, 1}) - poly(f7, {1, 1}), std::invalid_argument);
    CHECK_THROWS_AS(poly(f5, {1, 1}) * poly(f7, {1, 1}), std::invalid_argument);
    CHECK_THROWS_AS(poly(f5, {1, 1}).divmod(poly(f7, {1, 1})), std::invalid_argument);
    CHECK_THROWS_AS(poly(f5, {1, 1}).compose(poly(f7, {1, 1})), std::invalid_argument);
    CHECK_THROWS_AS(gcd(poly(f5, {1}), P::zero(f7)), std::invalid_argument);
    CHECK_THROWS_AS(P({f7.one()}, f5), std::invalid_argument);
    CHECK_THROWS_AS(poly(f5, {1, 1})(f7.one()), std::invalid_argument);
    CHECK_THROWS_AS(poly(f5, {1, 1}).scaled(f7.one()), std::invalid_argument);
    CHECK_THROWS_AS(P::from_roots({f7.one()}, f5), std::invalid_argument);
    CHECK_THROWS_AS(FiniteFieldCoefficients(nullptr), std::invalid_argument);
}

TEST_CASE("large moduli don't overflow") {
    const int p = 2147483647;                                                // 2^31 - 1, a prime
    auto f = ring(p);
    const E a = f.integer(p - 1), b = f.integer(p - 2);                      // -1 and -2
    CHECK(f.mul(a, b).int_value() == 2);
    CHECK(f.add(a, b).int_value() == p - 3);
    CHECK(f.mul(b, f.div(f.one(), b)).int_value() == 1);
    CHECK(P::from_roots({a, b}, f) == poly(f, {2, 3, 1}));
}
