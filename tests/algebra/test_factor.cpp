#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <random>
#include <stdexcept>
#include "cppmath/algebra/factor.hpp"

using namespace cppmath::algebra;

namespace {
// A residue mod p, and F_p as a coefficient ring that knows p at run time.
struct Residue {
    long long v;
    bool operator==(const Residue& o) const { return v == o.v; }
};
struct Fp {
    long long p;
    Residue zero() const { return {0}; }
    Residue one() const { return {1}; }
    Residue integer(int n) const { return {((n % p) + p) % p}; }
    bool is_zero(const Residue& a) const { return a.v == 0; }
    bool equal(const Residue& a, const Residue& b) const { return a.v == b.v; }
    Residue add(const Residue& a, const Residue& b) const { return {(a.v + b.v) % p}; }
    Residue sub(const Residue& a, const Residue& b) const { return {(a.v - b.v + p) % p}; }
    Residue mul(const Residue& a, const Residue& b) const { return {a.v * b.v % p}; }
    Residue neg(const Residue& a) const { return {(p - a.v) % p}; }
    Residue div(const Residue& a, const Residue& b) const {
        Residue inverse{1};   // b^(p-2), by Fermat
        for (long long k = 0; k < p - 2; ++k) inverse = mul(inverse, b);
        if (b.v == 0) throw std::invalid_argument("1/0");
        return mul(a, inverse);
    }
    void require(const Residue&) const {}
    bool operator==(const Fp& o) const { return p == o.p; }
    int characteristic() const { return static_cast<int>(p); }
    Residue pth_root(const Residue& a) const { return a; }
    unsigned long long size() const { return static_cast<unsigned long long>(p); }
    Residue element(unsigned long long k) const { return {static_cast<long long>(k % size())}; }
};

// GF(4) = F_2[w]/(w^2 + w + 1): elements 0, 1, w, w + 1 stored as two bits. Not a prime field, so the
// characteristic (2) and the size (4) differ.
struct GF4 {
    Residue zero() const { return {0}; }
    Residue one() const { return {1}; }
    Residue integer(int n) const { return {n & 1}; }
    bool is_zero(const Residue& a) const { return a.v == 0; }
    bool equal(const Residue& a, const Residue& b) const { return a.v == b.v; }
    Residue add(const Residue& a, const Residue& b) const { return {a.v ^ b.v}; }
    Residue sub(const Residue& a, const Residue& b) const { return add(a, b); }
    Residue neg(const Residue& a) const { return a; }
    Residue mul(const Residue& a, const Residue& b) const {
        long long r = 0;   // carry-less product, then w^2 = w + 1
        for (int bit = 0; bit < 2; ++bit)
            if (b.v >> bit & 1) r ^= a.v << bit;
        if (r & 4) r ^= 0b111;
        return {r};
    }
    Residue div(const Residue& a, const Residue& b) const {
        if (b.v == 0) throw std::invalid_argument("1/0");
        return mul(a, mul(b, b));   // b^3 = 1, so 1/b = b^2
    }
    void require(const Residue&) const {}
    bool operator==(const GF4&) const { return true; }
    int characteristic() const { return 2; }
    Residue pth_root(const Residue& a) const { return mul(a, a); }   // a^4 = a, so the square root of a is a^2
    unsigned long long size() const { return 4; }
    Residue element(unsigned long long k) const { return {static_cast<long long>(k % 4)}; }
};

template <class Ring>
using Poly = Polynomial<Residue, Ring>;

// The monic polynomial of degree n whose lower coefficients are the base-q digits of k.
template <class Ring>
Poly<Ring> monic(const Ring& ring, std::size_t n, unsigned long long k) {
    std::vector<Residue> c;
    for (std::size_t i = 0; i < n; ++i, k /= ring.size()) c.push_back(ring.element(k % ring.size()));
    c.push_back(ring.one());
    return Poly<Ring>(c, ring);
}

int mobius(std::size_t n) {
    int mu = 1;
    for (std::size_t r = 2; r * r <= n; ++r)
        if (n % r == 0) {
            n /= r;
            if (n % r == 0) return 0;
            mu = -mu;
        }
    return n > 1 ? -mu : mu;
}

// Gauss: the number of monic irreducibles of degree n over F_q is (1/n) Σ_{d | n} μ(d) q^(n/d).
long long irreducible_count(unsigned long long q, std::size_t n) {
    long long sum = 0;
    for (std::size_t d = 1; d <= n; ++d)
        if (n % d == 0) {
            long long power = 1;
            for (std::size_t i = 0; i < n / d; ++i) power *= static_cast<long long>(q);
            sum += mobius(d) * power;
        }
    return sum / static_cast<long long>(n);
}

template <class Ring>
void check_factorisation(const Poly<Ring>& f) {
    const auto factors = factor(f);
    Poly<Ring> product = Poly<Ring>::constant(f.leading(), f.ring());
    for (const auto& g : factors) {
        CHECK(is_irreducible(g.first));
        CHECK(g.first.leading() == f.ring().one());
        product = product * g.first.pow(g.second);
    }
    CHECK(product == f);
}

template <class Ring>
void check_field(const Ring& ring, std::size_t max_degree) {
    for (std::size_t n = 1; n <= max_degree; ++n) {
        unsigned long long all = 1;
        for (std::size_t i = 0; i < n; ++i) all *= ring.size();
        long long count = 0;
        for (unsigned long long k = 0; k < all; ++k) {
            const Poly<Ring> f = monic(ring, n, k);
            const bool irreducible = is_irreducible(f);
            count += irreducible;
            const auto factors = factor(f);
            CHECK(irreducible == (factors.size() == 1 && factors[0].second == 1));
            if (k % 7 == 0) check_factorisation(f);
        }
        INFO("q = " << ring.size() << ", n = " << n);
        CHECK(count == irreducible_count(ring.size(), n));
    }
}
}

TEST_CASE("is_irreducible counts the irreducibles exactly (Gauss's formula)") {
    check_field(Fp{2}, 10);
    check_field(Fp{3}, 6);
    check_field(Fp{5}, 4);
    check_field(Fp{7}, 3);
    check_field(GF4{}, 4);
}

TEST_CASE("known factorisations") {
    using P = Poly<Fp>;
    const Fp f2{2}, f3{3}, f5{5};
    auto p = [](const Fp& ring, std::vector<long long> c) {
        std::vector<Residue> r;
        for (long long v : c) r.push_back({((v % ring.p) + ring.p) % ring.p});
        return P(r, ring);
    };
    CHECK(is_irreducible(p(f2, {1, 1, 0, 0, 1})));                          // x^4 + x + 1
    CHECK_FALSE(is_irreducible(p(f2, {1, 0, 0, 0, 1})));                     // x^4 + 1 = (x + 1)^4
    auto f = factor(p(f2, {1, 0, 0, 0, 1}));
    REQUIRE(f.size() == 1);
    CHECK(f[0].first == p(f2, {1, 1}));
    CHECK(f[0].second == 4);
    CHECK(is_irreducible(p(f3, {1, 0, 1})));                                 // x^2 + 1, as -1 isn't a square mod 3
    f = factor(p(f5, {1, 0, 1}));                                            // but 2^2 = -1 mod 5
    REQUIRE(f.size() == 2);
    CHECK(f[0].first == p(f5, {-2, 1}));
    CHECK(f[1].first == p(f5, {2, 1}));
    CHECK_FALSE(is_irreducible(p(f5, {3})));                                 // constants are units
    CHECK(is_irreducible(p(f5, {3, 2})));
    CHECK(factor(p(f5, {3})).empty());
    CHECK_THROWS_AS(factor(P::zero(f5)), std::invalid_argument);
    CHECK_THROWS_AS(is_irreducible(P::zero(f5)), std::invalid_argument);
    CHECK_THROWS_AS(distinct_degree_factors(P::zero(f5)), std::invalid_argument);
    CHECK_THROWS_AS(distinct_degree_factors(p(f5, {1, 2, 1})), std::invalid_argument);   // (x + 1)^2
}

TEST_CASE("x^(q^n) - x is every monic irreducible of degree dividing n, once") {
    for (const auto& [q, n] : std::vector<std::pair<long long, std::size_t>>{{2, 6}, {3, 4}, {5, 2}, {7, 2}}) {
        const Fp ring{q};
        unsigned long long qn = 1;
        for (std::size_t i = 0; i < n; ++i) qn *= static_cast<unsigned long long>(q);
        const auto f = Poly<Fp>::monomial(ring.one(), qn, ring) - Poly<Fp>::x(ring);
        const auto factors = factor(f);
        std::size_t expected = 0;
        for (std::size_t d = 1; d <= n; ++d)
            if (n % d == 0) expected += static_cast<std::size_t>(irreducible_count(ring.size(), d));
        CHECK(factors.size() == expected);
        for (const auto& g : factors) {
            CHECK(g.second == 1);
            CHECK(n % static_cast<std::size_t>(g.first.degree()) == 0);
        }
        const auto groups = distinct_degree_factors(f);
        for (const auto& group : groups) CHECK(group.first.degree() % static_cast<std::ptrdiff_t>(group.second) == 0);
    }
}

TEST_CASE("random polynomials with repeated factors") {
    std::mt19937 rng(1);
    for (long long q : {2, 3, 5, 7, 13}) {
        const Fp ring{q};
        for (int t = 0; t < 60; ++t) {
            Poly<Fp> f = Poly<Fp>::constant(ring.element(1 + rng() % (q - 1)), ring);
            for (unsigned k = 1 + rng() % 4; k > 0; --k)
                f = f * monic(ring, 1 + rng() % 4, rng()).pow(1 + rng() % 4);
            check_factorisation(f);
        }
    }
    for (int t = 0; t < 60; ++t) {
        const GF4 ring;
        Poly<GF4> f = Poly<GF4>::constant(ring.element(1 + rng() % 3), ring);
        for (unsigned k = 1 + rng() % 4; k > 0; --k) f = f * monic(ring, 1 + rng() % 4, rng()).pow(1 + rng() % 4);
        check_factorisation(f);
    }
}
