#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include "cppmath/algebra/roots.hpp"

using namespace cppmath::algebra;
using cppmath::core::Rational;
using P = Polynomial<double>;
using Q = Polynomial<Rational>;
using C = std::complex<double>;

namespace {
Q q(const std::vector<long long>& c) {
    std::vector<Rational> r;
    for (long long k : c) r.push_back(Rational(k));
    return Q(r);
}

void check_complex(const P& p, const std::vector<ComplexRoot>& expected, double eps = 1e-10) {
    INFO("p = " << p.toString());
    auto roots = complex_roots(p);
    REQUIRE(roots.size() == expected.size());
    for (std::size_t i = 0; i < roots.size(); ++i) {
        CHECK(std::abs(roots[i].value - expected[i].value) <= eps * (1e-300 + std::abs(expected[i].value)));
        CHECK(roots[i].multiplicity == expected[i].multiplicity);
    }
}

// Arithmetic mod 5, whose characteristic is small enough to defeat the derivative.
struct F5 {
    int v;
    explicit F5(int x = 0) : v(((x % 5) + 5) % 5) {}
    F5 operator+(F5 o) const { return F5(v + o.v); }
    F5 operator-(F5 o) const { return F5(v - o.v); }
    F5 operator*(F5 o) const { return F5(v * o.v); }
    F5 operator-() const { return F5(-v); }
    F5 operator/(F5 o) const { return F5(v * o.v * o.v * o.v); }   // Fermat: 1/a = a^3
    bool operator==(F5 o) const { return v == o.v; }
};
}

TEST_CASE("square-free factorisation") {
    auto f = square_free_factors(q({-1, 1}) * q({-2, 1}).pow(2) * q({1, 0, 1}).pow(3).scaled(Rational(7)));
    REQUIRE(f.size() == 3);
    CHECK(f[0].first == q({-1, 1}));    CHECK(f[0].second == 1);
    CHECK(f[1].first == q({-2, 1}));    CHECK(f[1].second == 2);
    CHECK(f[2].first == q({1, 0, 1}));  CHECK(f[2].second == 3);

    CHECK(square_free_factors(q({5})).empty());
    f = square_free_factors(q({6, -5, 1}));                 // no repeated root
    REQUIRE(f.size() == 1);
    CHECK(f[0].first == q({6, -5, 1}));
    CHECK_THROWS_AS(square_free_factors(Q()), std::invalid_argument);

    // a tiny gap is still a gap
    f = square_free_factors(Q::from_roots({Rational(1), Rational(1000001, 1000000)}));
    REQUIRE(f.size() == 1);
    CHECK(f[0].second == 1);

    std::mt19937 rng(1);
    for (int i = 0; i < 100; ++i) {                          // the factors multiply back to p, and share no roots
        Q p = q({1 + static_cast<long long>(rng() % 3)});
        for (int k = 0; k < 2; ++k) p = p * q({static_cast<long long>(rng() % 5) - 2, 1}).pow(1 + rng() % 2);
        Q product = Q::constant(p.leading());
        auto factors = square_free_factors(p);
        for (std::size_t a = 0; a < factors.size(); ++a) {
            product = product * factors[a].first.pow(factors[a].second);
            CHECK(gcd(factors[a].first, factors[a].first.derivative()) == q({1}));
            for (std::size_t b = 0; b < a; ++b) CHECK(gcd(factors[a].first, factors[b].first) == q({1}));
        }
        CHECK(product == p);
    }

    using S = Polynomial<F5>;
    auto s = square_free_factors(S::from_roots({F5(1), F5(1), F5(3)}));
    REQUIRE(s.size() == 2);
    CHECK(s[1].first == S::from_roots({F5(1)}));
    CHECK_THROWS_AS(square_free_factors(S::monomial(F5(1), 5)), std::invalid_argument);   // (x^5)' = 0

    // the same field, with a ring that can take 5th roots (in F_5, a^5 = a)
    struct F5Ring : NumberRing<F5> {
        int characteristic() const { return 5; }
        F5 pth_root(const F5& a) const { return a; }
    };
    using R = Polynomial<F5, F5Ring>;
    auto r = square_free_factors(R::from_roots({F5(2), F5(2), F5(2), F5(2), F5(2), F5(4)}));   // (x - 2)^5 (x - 4)
    REQUIRE(r.size() == 2);
    CHECK(r[0].first == R::from_roots({F5(4)}));  CHECK(r[0].second == 1);
    CHECK(r[1].first == R::from_roots({F5(2)}));  CHECK(r[1].second == 5);
}

TEST_CASE("complex roots: known values") {
    check_complex(P{5}, {});
    check_complex(P{-6, 2}, {{3, 1}});
    check_complex(P{1, 0, 1}, {{C(0, -1), 1}, {C(0, 1), 1}});
    check_complex(P{5, 2, 1}, {{C(-1, -2), 1}, {C(-1, 2), 1}});
    check_complex(P{0, 0, 0, 2}, {{0, 3}});
    check_complex(P{0, 0, -1, 1}, {{0, 2}, {1, 1}});
    check_complex(P{1, 1e8, 1}, {{-1e8, 1}, {-1e-8, 1}});
    check_complex(P::from_roots({1, 2, 3, 4, 5, 6}), {{1, 1}, {2, 1}, {3, 1}, {4, 1}, {5, 1}, {6, 1}});

    auto unity = complex_roots(P::monomial(1, 30) - P{1});   // the 30th roots of unity
    REQUIRE(unity.size() == 30);
    for (const auto& r : unity) CHECK(std::abs(std::pow(r.value, 30) - 1.0) < 1e-12);
}

TEST_CASE("complex roots: multiplicities") {
    check_complex(P{1, -2, 1}, {{1, 2}});
    check_complex(P::from_roots({0.1, 0.1}), {{0.1, 2}});                    // coefficients already rounded
    check_complex(P::from_roots(std::vector<double>(10, 1.0)), {{1, 10}});
    check_complex(P{1, 0, 1}.pow(3), {{C(0, -1), 3}, {C(0, 1), 3}});
    check_complex(P::from_roots({1, 1, 1, 2, 2, -3}) * P{5, 2, 1}.pow(2),
                  {{-3, 1}, {C(-1, -2), 2}, {C(-1, 2), 2}, {1, 3}, {2, 2}});
    check_complex(P::from_roots({1, 1, 1, 1, 1, 1.3, -2}), {{-2, 1}, {1, 5}, {1.3, 1}});
    check_complex(P::from_roots({1e-6, 1e-6, 1, 1e6, 1e6}), {{1e-6, 2}, {1, 1}, {1e6, 2}});
    check_complex(P::from_roots({1e-6, 2e-6, 1, 1e6}), {{1e-6, 1}, {2e-6, 1}, {1, 1}, {1e6, 1}});

    // the tolerance decides when close roots count as one
    CHECK(complex_roots(P::from_roots({1, 1 + 1e-5})).size() == 2);
    CHECK(complex_roots(P::from_roots({1, 1 + 1e-5}), 1e-8).size() == 1);
    CHECK(complex_roots(P::from_roots({1, 1 + 1e-7})).size() == 1);
}

TEST_CASE("complex roots: extreme sizes") {
    check_complex(P{1e200, 1, 1e-200}, {{C(-5e199, -std::sqrt(0.75) * 1e200), 1}, {C(-5e199, std::sqrt(0.75) * 1e200), 1}});
    check_complex(P{1e308, 1e308, 1e308}, {{C(-0.5, -std::sqrt(0.75)), 1}, {C(-0.5, std::sqrt(0.75)), 1}});
    CHECK(complex_roots(P{1e-300, 0, 0, 1e300}).size() == 3);
    const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    CHECK_THROWS_AS(complex_roots(P{1, 1, 5e-324}), std::invalid_argument);   // a root near -2e323
    CHECK_THROWS_AS(complex_roots(P{5e-324, 1e308, 5e-324}), std::invalid_argument);
    CHECK_THROWS_AS(complex_roots(P()), std::invalid_argument);
    CHECK_THROWS_AS(complex_roots(P{1, inf}), std::invalid_argument);
    CHECK_THROWS_AS(complex_roots(P{1, nan, 1}), std::invalid_argument);
    CHECK_THROWS_AS(complex_roots(P{1, 1}, -1), std::invalid_argument);
    CHECK_THROWS_AS(complex_roots(P{1, 1}, nan), std::invalid_argument);
}

TEST_CASE("complex roots: random coefficients up to degree 60") {
    std::mt19937 rng(2);
    std::uniform_real_distribution<double> u(-3, 3);
    for (int t = 0; t < 150; ++t) {
        std::vector<double> c(2 + rng() % 60);
        for (auto& k : c) k = u(rng);
        P p(c);
        std::ptrdiff_t total = 0;
        auto roots = complex_roots(p);
        for (const auto& r : roots) {
            total += r.multiplicity;
            C value = 0;
            double size = 0;
            for (std::size_t i = c.size(); i-- > 0;) {
                value = value * r.value + c[i];
                size = size * std::abs(r.value) + std::fabs(c[i]);
            }
            CHECK(std::abs(value) <= 1e-12 * size);
            bool paired = false;                             // closed under conjugation, exactly
            for (const auto& s : roots) paired = paired || s.value == std::conj(r.value);
            CHECK(paired);
        }
        CHECK(total == p.degree());
        CHECK(roots.size() == static_cast<std::size_t>(p.degree()));          // none are repeated
    }
}

TEST_CASE("complex roots: random multiplicities") {
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> u(-3, 3);
    for (int t = 0; t < 300; ++t) {
        P p{1};
        std::vector<ComplexRoot> planted;
        for (unsigned k = 1 + rng() % 4; k > 0;) {
            const bool real = rng() % 2;
            const C z = real ? C(u(rng), 0) : C(u(rng), 0.4 + std::fabs(u(rng)));
            bool apart = true;
            for (const auto& w : planted) apart = apart && std::abs(w.value - z) > 0.5;
            if (!apart) continue;
            const unsigned m = 1 + rng() % 4;
            planted.push_back({z, m});
            if (!real) planted.push_back({std::conj(z), m});
            p = p * (real ? P{-z.real(), 1} : P{std::norm(z), -2 * z.real(), 1}).pow(m);
            --k;
        }
        auto roots = complex_roots(p);
        REQUIRE(roots.size() == planted.size());
        for (const auto& w : planted) {
            bool found = false;
            for (const auto& r : roots) found = found || (std::abs(r.value - w.value) < 1e-6 && r.multiplicity == w.multiplicity);
            CHECK(found);
        }
    }
}

TEST_CASE("real roots with multiplicity: double and exact agree") {
    auto exact = real_roots_with_multiplicity(q({-1, 1}).pow(2) * q({2, 1}) * q({-1, 2}).pow(3) * q({1, 0, 1}));
    auto approx = real_roots_with_multiplicity(P{-1, 1}.pow(2) * P{2, 1} * P{-1, 2}.pow(3) * P{1, 0, 1});
    REQUIRE(exact.size() == 3);
    REQUIRE(approx.size() == 3);
    const double values[] = {-2, 0.5, 1};
    const unsigned multiplicities[] = {1, 3, 2};
    for (int i = 0; i < 3; ++i) {
        CHECK(exact[i].value == doctest::Approx(values[i]));
        CHECK(approx[i].value == doctest::Approx(values[i]));
        CHECK(exact[i].multiplicity == multiplicities[i]);
        CHECK(approx[i].multiplicity == multiplicities[i]);
    }
    CHECK(real_roots_with_multiplicity(P{1, 0, 1}).empty());
    CHECK(real_roots_with_multiplicity(q({1, 0, 1})).empty());
    CHECK_THROWS_AS(real_roots_with_multiplicity(Q()), std::invalid_argument);
    CHECK_THROWS_AS(real_roots_with_multiplicity(P()), std::invalid_argument);

    std::mt19937 rng(4);                                     // without repeats, the same as real_roots
    for (int t = 0; t < 200; ++t) {
        std::vector<double> r;
        double at = -4;
        for (unsigned n = 1 + rng() % 6; n > 0; --n) r.push_back(at += 0.3 + static_cast<double>(rng() % 1000) / 1000);
        P p = P::from_roots(r) * P{1, 0, 1};
        auto plain = real_roots(p);
        auto with = real_roots_with_multiplicity(p);
        REQUIRE(with.size() == plain.size());
        for (std::size_t i = 0; i < plain.size(); ++i) CHECK(with[i].value == doctest::Approx(plain[i]).epsilon(1e-9));
    }
}

TEST_CASE("complex coefficients: every root, with multiplicities") {
    using PC = Polynomial<C>;
    const C i(0, 1);
    // (z - i)^2 (z + 2) (z - (1 + i)): no conjugate pairs, since the coefficients aren't real
    PC p = PC{-i, 1}.pow(2) * PC{2, 1} * PC{-(1.0 + i), 1};
    auto roots = complex_roots(p);
    REQUIRE(roots.size() == 3);
    CHECK(roots[0].value.real() == doctest::Approx(-2));
    CHECK(std::abs(roots[1].value - i) < 1e-8);
    CHECK(roots[1].multiplicity == 2);
    CHECK(std::abs(roots[2].value - (1.0 + i)) < 1e-8);
    // z^2 - i: the square roots of i
    roots = complex_roots(PC{-i, 0, 1});
    REQUIRE(roots.size() == 2);
    CHECK(std::abs(roots[1].value - std::polar(1.0, M_PI / 4)) < 1e-12);
    // real coefficients given as complex ones give the same roots as the real version
    const auto as_real = complex_roots(P{6, -5, 1} * P{1, 0, 1});
    const auto as_complex = complex_roots(PC{6, -5, 1} * PC{1, 0, 1});
    REQUIRE(as_real.size() == as_complex.size());
    for (const auto& r : as_real) {   // as sets: rounding may order ±i differently, their real parts being ~1e-17
        bool found = false;
        for (const auto& z : as_complex) found = found || std::abs(r.value - z.value) < 1e-10;
        CHECK(found);
    }
    CHECK_THROWS_AS(complex_roots(PC()), std::invalid_argument);
}

TEST_CASE("the fundamental theorem of algebra: n roots, and a factorisation over C") {
    const auto f = factor_over_complex(P{-1, 0, 0, 0, 1});   // z^4 - 1 = (z - 1)(z + 1)(z - i)(z + i)
    CHECK(f.degree() == 4);
    CHECK(f.roots.size() == 4);
    CHECK(f.leading == C(1));
    const auto g = factor_over_complex(P{2, -6, 6, -2});     // -2 (z - 1)^3
    REQUIRE(g.roots.size() == 1);
    CHECK(g.roots[0].multiplicity == 3);
    CHECK(g.leading == C(-2));
    CHECK(factor_over_complex(P{5}).roots.empty());           // a nonzero constant: degree 0, no roots
    CHECK_THROWS_AS(factor_over_complex(P()), std::invalid_argument);

    std::mt19937 rng(29);   // random polynomials, real and complex: the product of the factors is p
    std::uniform_real_distribution<double> coefficient(-5, 5);
    for (int t = 0; t < 100; ++t) {
        std::vector<C> c;
        for (unsigned n = 2 + rng() % 8; n > 0; --n) c.emplace_back(coefficient(rng), t % 2 ? coefficient(rng) : 0);
        if (c.back() == 0.0) c.back() = 1;
        const Polynomial<C> p(c);
        const ComplexFactorization h = factor_over_complex(p);
        CHECK(h.degree() == static_cast<std::size_t>(p.degree()));
        for (const C z : {C(0.3, -0.7), C(-1.2, 0.4), C(2, 1)}) {
            C value = 0;
            for (std::size_t k = c.size(); k-- > 0;) value = value * z + c[k];
            CHECK(std::abs(h(z) - value) <= 1e-8 * (1 + std::abs(value)));
        }
    }
}
