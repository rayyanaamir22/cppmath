#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <random>
#include <stdexcept>
#include "cppmath/algebra/factor_rational.hpp"

using namespace cppmath::algebra;
using cppmath::core::Rational;
using cppmath::number_theory::BigInteger;
using cppmath::number_theory::BigRational;
using Q = RationalPolynomial;

namespace {
Q z(const std::vector<long long>& c) {
    std::vector<BigRational> r(c.begin(), c.end());
    return Q(r);
}

// Multiplies the factorisation back out.
Q expand(const RationalFactorization& f) {
    Q product = Q::constant(f.unit);
    for (const auto& g : f.factors) product = product * g.first.pow(g.second);
    return product;
}

void check_normalised(const RationalFactorization& f) {
    for (const auto& g : f.factors) {
        CHECK(g.first.degree() >= 1);
        CHECK(g.first.leading().sign() > 0);
        BigInteger content(0);
        for (const BigRational& c : g.first.coefficients()) {
            CHECK(c.is_integer());
            content = gcd(content, c.numerator());
        }
        CHECK(content == BigInteger(1));
    }
}

// x^n - 1 is the product of the cyclotomic polynomials Φ_d for d dividing n, and each is irreducible over ℚ, of
// degree φ(d).
std::size_t euler_phi(std::size_t n) {
    std::size_t count = 0;
    for (std::size_t k = 1; k <= n; ++k) {
        std::size_t a = k, b = n;
        while (b) { const std::size_t t = a % b; a = b; b = t; }
        count += a == 1;
    }
    return count;
}
}

TEST_CASE("known factorisations") {
    auto f = factor_rational(z({-1, 0, 0, 0, 1}));                          // x^4 - 1 = (x - 1)(x + 1)(x^2 + 1)
    REQUIRE(f.factors.size() == 3);
    CHECK(f.factors[0].first == z({-1, 1}));
    CHECK(f.factors[1].first == z({1, 1}));
    CHECK(f.factors[2].first == z({1, 0, 1}));
    CHECK(f.unit == BigRational(1));

    f = factor_rational(z({1, 5, 6}));                                       // 6x^2 + 5x + 1 = (2x + 1)(3x + 1)
    REQUIRE(f.factors.size() == 2);
    CHECK(expand(f) == z({1, 5, 6}));

    // x^4 + 1 splits modulo every prime but is irreducible over ℚ: recombination has to find that out
    CHECK(is_irreducible_rational(z({1, 0, 0, 0, 1})));
    CHECK(is_irreducible_rational(z({1, 0, -10, 0, 1})));                    // x^4 - 10x^2 + 1, with root √2 + √3
    CHECK(is_irreducible_rational(z({-2, 0, 1})));                           // x^2 - 2
    // the minimal polynomial of √2 + √3 + √5: degree 8, and modulo every prime a product of linear and quadratic factors
    CHECK(is_irreducible_rational(z({576, 0, -960, 0, 352, 0, -40, 0, 1})));
    CHECK_FALSE(is_irreducible_rational(z({576, 0, -960, 0, 352, 0, -40, 0, 1}) * z({1, 0, -10, 0, 1})));
    CHECK_FALSE(is_irreducible_rational(z({-4, 0, 1})));                     // x^2 - 4
    CHECK_FALSE(is_irreducible_rational(z({7})));                            // a unit
    CHECK(factor_rational(z({7})).factors.empty());
    CHECK(factor_rational(z({7})).unit == BigRational(7));

    // repeated factors and a unit: -3 (x - 2)^3 (x^2 + 1)^2
    const Q g = z({-2, 1}).pow(3) * z({1, 0, 1}).pow(2) * Q::constant(BigRational(-3));
    f = factor_rational(g);
    REQUIRE(f.factors.size() == 2);
    CHECK(f.factors[0].first == z({-2, 1}));
    CHECK(f.factors[0].second == 3);
    CHECK(f.factors[1].first == z({1, 0, 1}));
    CHECK(f.factors[1].second == 2);
    CHECK(f.unit == BigRational(-3));

    // rational coefficients: (x - 1/2)(x + 2/3) = (1/6)(2x - 1)(3x + 2)
    const Polynomial<Rational> r = Polynomial<Rational>::from_roots({Rational(1, 2), Rational(-2, 3)});
    f = factor_rational(r);
    REQUIRE(f.factors.size() == 2);
    CHECK(f.unit == BigRational(BigInteger(1), BigInteger(6)));
    CHECK(expand(f) == to_big_rational(r));
    check_normalised(f);

    CHECK_THROWS_AS(factor_rational(Q()), std::invalid_argument);
}

TEST_CASE("x^n - 1 splits into cyclotomic polynomials") {
    for (std::size_t n = 1; n <= 36; ++n) {
        INFO("n = " << n);
        const Q f = Q::monomial(BigRational(1), n) - Q::constant(BigRational(1));
        const auto result = factor_rational(f);
        std::size_t divisors = 0;
        std::vector<std::size_t> degrees, expected;
        for (std::size_t d = 1; d <= n; ++d)
            if (n % d == 0) {
                ++divisors;
                expected.push_back(euler_phi(d));
            }
        for (const auto& g : result.factors) {
            degrees.push_back(static_cast<std::size_t>(g.first.degree()));
            CHECK(g.second == 1);
        }
        std::sort(degrees.begin(), degrees.end());
        std::sort(expected.begin(), expected.end());
        CHECK(result.factors.size() == divisors);
        CHECK(degrees == expected);
        CHECK(expand(result) == f);
        check_normalised(result);
    }
}

TEST_CASE("random products factor back") {
    std::mt19937 rng(1);
    for (int t = 0; t < 120; ++t) {
        Q f = Q::constant(BigRational(BigInteger(static_cast<long long>(rng() % 19) - 9 + 10), BigInteger(1 + rng() % 5)));
        std::size_t planted = 0;
        for (unsigned k = 1 + rng() % 3; k > 0; --k) {
            std::vector<long long> c(2 + rng() % 3);
            for (auto& v : c) v = static_cast<long long>(rng() % 21) - 10;
            if (c.back() == 0) c.back() = 1;
            f = f * z(c).pow(1 + rng() % 3);
            ++planted;
        }
        const auto result = factor_rational(f);
        INFO("t = " << t);
        CHECK(expand(result) == f);
        check_normalised(result);
        for (const auto& g : result.factors) {                                  // each factor is irreducible: factoring
            const auto again = factor_rational(g.first);                        // it gives itself back
            REQUIRE(again.factors.size() == 1);
            CHECK(again.factors[0].first == g.first);
        }
    }
}

TEST_CASE("large coefficients") {
    // (x - 10^20)(3x + 7)(x^2 + 10^15 + 1): the bound forces a high power of p
    const BigInteger big = BigInteger(10).pow(20);
    const Q f = Q({BigRational(-big), BigRational(1)}) * z({7, 3}) *
                Q({BigRational(BigInteger(10).pow(15) + BigInteger(1)), BigRational(0), BigRational(1)});
    const auto result = factor_rational(f);
    REQUIRE(result.factors.size() == 3);
    CHECK(expand(result) == f);
    CHECK(result.factors[0].first == Q({BigRational(-big), BigRational(1)}));
}
