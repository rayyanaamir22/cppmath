#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <memory>
#include <random>
#include <stdexcept>
#include "cppmath/abstract_algebra/field/FieldCoefficients.hpp"
#include "cppmath/algebra/factor.hpp"
#include "cppmath/algebra/irreducible.hpp"
#include "cppmath/algebra/roots.hpp"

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
    P all = P::from_roots(std::make_shared<FiniteField>(5)->elements(), f);                     // every element: x^5 - x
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
    CHECK(f.mul(a, b).residue() == 2);
    CHECK(f.add(a, b).residue() == p - 3);
    CHECK(f.mul(b, f.div(f.one(), b)).residue() == 1);
    CHECK(P::from_roots({a, b}, f) == poly(f, {2, 3, 1}));
}

namespace {
// How many times (x - a) divides f.
unsigned multiplicity(P f, const E& a) {
    const P linear = P(std::vector<E>{f.ring().neg(a), f.ring().one()}, f.ring());
    unsigned m = 0;
    while (!f.is_zero() && (f % linear).is_zero()) {
        f = f / linear;
        ++m;
    }
    return m;
}

void check_factorisation(const P& f) {
    const auto& ring = f.ring();
    const auto factors = square_free_factors(f);
    P product = P::constant(f.leading(), ring);
    for (std::size_t a = 0; a < factors.size(); ++a) {
        const P& g = factors[a].first;
        CHECK(g.degree() > 0);
        CHECK(g.leading().equals(ring.one()));
        CHECK(gcd(g, g.derivative()) == P::constant(ring.one(), ring));          // no repeated root
        if (a > 0) CHECK(factors[a - 1].second < factors[a].second);
        for (std::size_t b = 0; b < a; ++b) CHECK(gcd(g, factors[b].first) == P::constant(ring.one(), ring));
        product = product * g.pow(factors[a].second);
    }
    CHECK(product == f);
    // each root of f in F_p turns up in the factor of its multiplicity
    for (int v = 0; v < ring.characteristic(); ++v) {
        const E a = ring.integer(v);
        unsigned found = 0;
        for (const auto& factor : factors)
            if (ring.is_zero(factor.first(a))) found = factor.second;
        CHECK(found == multiplicity(f, a));
    }
}
}

TEST_CASE("square-free factorisation in characteristic p") {
    for (int p : {2, 3, 5, 7}) {
        auto f = ring(p);
        INFO("p = " << p);
        const P x = P::x(f), one = P::constant(f.one(), f);
        const auto factors = square_free_factors(x.pow(p));                     // (x^p)' = 0
        REQUIRE(factors.size() == 1);
        CHECK(factors[0].first == x);
        CHECK(factors[0].second == static_cast<unsigned>(p));
        check_factorisation(x.pow(p));
        check_factorisation(x.pow(p * p) * (x - one));                         // multiplicity p^2
        check_factorisation((x - one).pow(p + 1));
        check_factorisation(x.pow(p) - x);                                     // every element, once each
        check_factorisation((x * x + x + one).pow(p) * (x + one).pow(2 * p + 1));

        std::mt19937 rng(static_cast<unsigned>(p));
        for (int n = 0; n < 150; ++n) {
            P g = P::constant(f.integer(1 + static_cast<int>(rng() % (p - 1))), f);
            for (unsigned k = rng() % 4; k > 0; --k) {
                std::vector<int> c(2 + rng() % 2);
                for (int& v : c) v = static_cast<int>(rng() % p);
                c.back() = 1;
                g = g * poly(f, c).pow(1 + rng() % (2 * p + 2));
            }
            check_factorisation(g);
        }
    }
    CHECK_THROWS_AS(square_free_factors(P::zero(ring(3))), std::invalid_argument);
}

TEST_CASE("factoring over FiniteField") {
    auto f = ring(7);
    const P x = P::x(f), one = P::constant(f.one(), f);
    CHECK(is_irreducible(x * x + one));                                      // -1 is not a square mod 7
    CHECK_FALSE(is_irreducible(x * x - P::constant(f.integer(2), f)));      // but 2 = 3^2
    const auto all = factor(x.pow(7) - x);                                   // the 7 linear factors x - a
    REQUIRE(all.size() == 7);
    for (std::size_t a = 0; a < 7; ++a) {
        CHECK(all[a].first.degree() == 1);
        CHECK(all[a].second == 1);
    }
    const P g = (x * x + one).pow(3) * (x - one).pow(7) * P::constant(f.integer(4), f);
    const auto parts = factor(g);
    REQUIRE(parts.size() == 2);
    CHECK(parts[0].first == x - one);
    CHECK(parts[0].second == 7);
    CHECK(parts[1].first == x * x + one);
    CHECK(parts[1].second == 3);
}

TEST_CASE("Bézout's identity and coprimality over F_p") {
    auto f = ring(7);
    const P a = poly(f, {1, 0, 1}), b = poly(f, {3, 1});   // x² + 1 and x + 3 over F_7: 3² + 1 = 10 = 3, not 0
    auto bz = extended_gcd(a, b);
    CHECK(bz.s * a + bz.t * b == bz.g);
    CHECK(bz.g.degree() == 0);
    CHECK(coprime(a, b));
    auto g2 = ring(2);   // over F_2, x² + 1 = (x + 1)², so it shares x + 1 with x + 1
    CHECK_FALSE(coprime(poly(g2, {1, 0, 1}), poly(g2, {1, 1})));
}
