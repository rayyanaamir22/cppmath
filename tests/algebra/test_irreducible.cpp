#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/algebra/irreducible.hpp"
#include "cppmath/core/Rational.hpp"
#include <cmath>
#include <random>
#include <stdexcept>

using namespace cppmath::algebra;
using cppmath::number_theory::BigRational;
using Q = RationalPolynomial;

namespace {
Q q(const std::vector<long long>& c) {
    std::vector<BigRational> v;
    for (long long k : c) v.push_back(BigRational(k));
    return Q(v);
}
} // namespace

TEST_CASE("irreducibility depends on the coefficient ring") {
    const Q x2_minus_2 = q({-2, 0, 1}), x2_plus_1 = q({1, 0, 1}), two_x_plus_2 = q({2, 2});
    // x² - 2: irreducible over Q and Z, not over R (±√2)
    CHECK(is_irreducible(x2_minus_2, Over::Integers));
    CHECK(is_irreducible(x2_minus_2, Over::Rationals));
    CHECK_FALSE(is_irreducible(x2_minus_2, Over::Reals));
    // x² + 1: irreducible over R, not over C (±i)
    CHECK(is_irreducible(x2_plus_1, Over::Reals));
    CHECK_FALSE(is_irreducible(x2_plus_1, Over::Complex));
    // 2x + 2 = 2(x + 1): irreducible over Q, where 2 is a unit, but not over Z
    CHECK(is_irreducible(two_x_plus_2, Over::Rationals));
    CHECK_FALSE(is_irreducible(two_x_plus_2, Over::Integers));
    // constants: units over a field; over Z, irreducible exactly when ± a prime
    CHECK_FALSE(is_irreducible(q({5}), Over::Rationals));
    CHECK(is_irreducible(q({-7}), Over::Integers));
    CHECK_FALSE(is_irreducible(q({6}), Over::Integers));
    CHECK_FALSE(is_irreducible(q({1}), Over::Integers));
    // degree 3 and up always factors over R; degree 2 and up over C
    CHECK_FALSE(is_irreducible(q({1, 0, 0, 1}), Over::Reals));
    CHECK(is_irreducible(q({3, 1}), Over::Complex));
    CHECK(is_irreducible(q({1, 1, 0, 0, 1}), Over::Rationals));   // x⁴ + x + 1
    CHECK_FALSE(is_irreducible(q({-1, 0, 0, 0, 1}), Over::Rationals));
    CHECK_THROWS_AS(is_irreducible(Q(), Over::Rationals), std::invalid_argument);
    CHECK_THROWS_AS(is_irreducible(Q({BigRational(1, 2), BigRational(1)}), Over::Integers), std::invalid_argument);
}

TEST_CASE("prime polynomials are the irreducible ones (unique factorisation domains)") {
    for (const Q& p : {q({-2, 0, 1}), q({1, 0, 1}), q({2, 2}), q({7}), q({1, 0, 0, 1})})
        for (Over r : {Over::Integers, Over::Rationals, Over::Reals, Over::Complex}) CHECK(is_prime(p, r) == is_irreducible(p, r));
}

TEST_CASE("Bézout's identity and coprimality") {
    const Q a = q({-1, 0, 1}), b = q({-2, 1});                 // x² - 1 and x - 2: coprime
    auto bz = extended_gcd(a, b);
    CHECK(bz.g == q({1}));
    CHECK(bz.s * a + bz.t * b == bz.g);
    CHECK(coprime(a, b));
    const Q c = q({-1, 1}) * q({3, 1}), d = q({-1, 1}) * q({1, 0, 1});   // a common factor x - 1
    bz = extended_gcd(c, d);
    CHECK(bz.g == q({-1, 1}));
    CHECK(bz.s * c + bz.t * d == bz.g);
    CHECK_FALSE(coprime(c, d));
    CHECK_FALSE(coprime(Q(), Q()));
    CHECK(coprime(q({5}), q({-1, 0, 1})));                    // a nonzero constant is coprime to everything
    CHECK(extended_gcd(Q(), Q()).g.is_zero());

    std::mt19937 rng(31);   // random pairs: s a + t b = gcd, and the degrees stay below the other's
    for (int t = 0; t < 100; ++t) {
        auto random = [&] {
            std::vector<long long> v(1 + rng() % 6);
            for (auto& k : v) k = static_cast<long long>(rng() % 11) - 5;
            return q(v);
        };
        const Q x = random(), y = random();
        if (x.is_zero() || y.is_zero()) continue;
        const auto e = extended_gcd(x, y);
        CHECK(e.s * x + e.t * y == e.g);
        CHECK(e.g == gcd(x, y));
        CHECK(coprime(x, y) == (e.g.degree() == 0));
        if (x.degree() > 0 && y.degree() > 0) {
            CHECK(e.s.degree() < y.degree());
            CHECK(e.t.degree() < x.degree());
        }
    }
    // core::Rational coefficients too
    using R = Polynomial<cppmath::core::Rational>;
    const R u{cppmath::core::Rational(-1), cppmath::core::Rational(0), cppmath::core::Rational(1)};
    const R v{cppmath::core::Rational(1), cppmath::core::Rational(1)};
    CHECK_FALSE(coprime(u, v));   // x + 1 divides x² - 1
}

TEST_CASE("factoring over R: linear factors and irreducible quadratics") {
    using P = Polynomial<double>;
    // 2 (x - 1)(x² + 1)(x + 3)²
    const P p = P{2} * P{-1, 1} * P{1, 0, 1} * P{3, 1} * P{3, 1};
    const RealFactorization f = factor_over_reals(p);
    CHECK(f.leading == doctest::Approx(2));
    REQUIRE(f.factors.size() == 3);
    CHECK(f.factors[0].first.coefficients()[0] == doctest::Approx(3));   // x + 3, twice
    CHECK(f.factors[0].second == 2);
    CHECK(f.factors[1].first.coefficients()[0] == doctest::Approx(-1));  // x - 1
    CHECK(f.factors[2].first.degree() == 2);                              // x² + 1
    CHECK(f.factors[2].first.coefficients()[0] == doctest::Approx(1));
    CHECK(std::fabs(f.factors[2].first.coefficients()[1]) < 1e-12);
    for (const auto& factor : f.factors)   // each factor is irreducible over R
        if (factor.first.degree() == 2) {
            const auto& c = factor.first.coefficients();
            CHECK(c[1] * c[1] - 4 * c[0] < 0);
        }
    CHECK(factor_over_reals(P{4}).factors.empty());
    CHECK_THROWS_AS(factor_over_reals(P()), std::invalid_argument);
}
