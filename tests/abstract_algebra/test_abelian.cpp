#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/abstract_algebra/group/AbelianGroup.hpp"
#include "cppmath/abstract_algebra/quaternion/Quaternions.hpp"
#include <functional>
#include <random>
#include <stdexcept>

using namespace cppmath::abstract_algebra;
using cppmath::number_theory::BigInteger;
using G = FinitelyGeneratedAbelianGroup;

namespace {
std::vector<BigInteger> ints(std::initializer_list<long long> v) {
    std::vector<BigInteger> out;
    for (long long x : v) out.push_back(BigInteger(x));
    return out;
}
IntegerMatrix matrix(std::initializer_list<std::initializer_list<long long>> rows) {
    IntegerMatrix out;
    for (const auto& r : rows) out.push_back(ints(r));
    return out;
}
BigInteger gcd_of_minors(const IntegerMatrix& a, std::size_t k);   // below
} // namespace

TEST_CASE("Smith normal form: d1 | d2 | ..., zeros last") {
    CHECK(smith_normal_form(matrix({{2, 4, 4}, {-6, 6, 12}, {10, -4, -16}})) == ints({2, 6, 12}));
    CHECK(smith_normal_form(matrix({{2, 0}, {0, 3}})) == ints({1, 6}));   // ℤ/2 ⊕ ℤ/3 = ℤ/6
    CHECK(smith_normal_form(matrix({{0, 0}, {0, 0}})) == ints({0, 0}));
    CHECK(smith_normal_form(matrix({{6, 4}})) == ints({2}));
    CHECK(smith_normal_form({}).empty());
    CHECK_THROWS_AS(smith_normal_form(matrix({{1, 2}, {3}})), std::invalid_argument);

    std::mt19937 rng(31);   // d1 ⋯ dk is the gcd of the k x k minors
    for (int t = 0; t < 80; ++t) {
        const std::size_t m = 1 + rng() % 3, n = 1 + rng() % 3;
        IntegerMatrix a(m, std::vector<BigInteger>(n));
        for (auto& row : a)
            for (auto& x : row) x = BigInteger(static_cast<long long>(rng() % 21) - 10);
        const auto d = smith_normal_form(a);
        BigInteger product(1);
        for (std::size_t k = 1; k <= d.size(); ++k) {
            product *= d[k - 1];
            CHECK(product == gcd_of_minors(a, k));
            if (k > 1 && !d[k - 2].is_zero()) CHECK((d[k - 1] % d[k - 2]).is_zero());
        }
    }
}

TEST_CASE("the fundamental theorem: invariant factors and elementary divisors") {
    const G g(2, ints({2, 3, 4}));   // ℤ² ⊕ ℤ/2 ⊕ ℤ/3 ⊕ ℤ/4 = ℤ² ⊕ ℤ/2 ⊕ ℤ/12
    CHECK(g.free_rank() == 2);
    CHECK(g.invariant_factors() == ints({2, 12}));
    CHECK(g.toString() == "ℤ^2 ⊕ ℤ/2 ⊕ ℤ/12");
    CHECK(g.toLatex() == "\\mathbb{Z}^{2} \\oplus \\mathbb{Z}/2\\mathbb{Z} \\oplus \\mathbb{Z}/12\\mathbb{Z}");
    const auto e = g.elementary_divisors();   // 2, 4, 3
    REQUIRE(e.size() == 3);
    CHECK(e[0] == std::make_pair(BigInteger(2), 1u));
    CHECK(e[1] == std::make_pair(BigInteger(2), 2u));
    CHECK(e[2] == std::make_pair(BigInteger(3), 1u));
    CHECK_FALSE(g.is_finite());
    CHECK_THROWS_AS(g.order(), std::domain_error);
    CHECK(G(0, ints({6, 10})).order() == BigInteger(60));
    CHECK(G(0, ints({2, 3})) == G(0, ints({6})));            // ℤ/2 ⊕ ℤ/3 ≅ ℤ/6: coprime orders combine
    CHECK(G(0, ints({2, 2})) != G(0, ints({4})));            // but ℤ/2 ⊕ ℤ/2 is not ℤ/4
    CHECK(G(0, ints({2, 2})).toString() == "ℤ/2 ⊕ ℤ/2");
    CHECK(G().toString() == "0");
    CHECK(G(1).is_cyclic());
    CHECK(G(0, ints({1, 1})).toString() == "0");
    CHECK_THROWS_AS(G(0, ints({0})), std::invalid_argument);
}

TEST_CASE("presentations: generators and relations") {
    // ⟨a, b | 2a = 0, 4b = 0⟩ = ℤ/2 ⊕ ℤ/4; ⟨a, b | 2a + 4b = 0⟩ = ℤ ⊕ ℤ/2; no relations: ℤ³
    CHECK(G::from_presentation(2, matrix({{2, 0}, {0, 4}})).toString() == "ℤ/2 ⊕ ℤ/4");
    CHECK(G::from_presentation(2, matrix({{2, 4}})).toString() == "ℤ ⊕ ℤ/2");
    CHECK(G::from_presentation(3, {}).toString() == "ℤ^3");
    CHECK(G::from_presentation(1, matrix({{1}})).toString() == "0");
    // the example of the Smith form above: ℤ³ / ⟨rows⟩ = ℤ/2 ⊕ ℤ/6 ⊕ ℤ/12
    CHECK(G::from_presentation(3, matrix({{2, 4, 4}, {-6, 6, 12}, {10, -4, -16}})).toString() == "ℤ/2 ⊕ ℤ/6 ⊕ ℤ/12");
    CHECK_THROWS_AS(G::from_presentation(2, matrix({{1}})), std::invalid_argument);
}

TEST_CASE("the structure of finite abelian groups from their multiplication tables") {
    CHECK(structure_of(example::CyclicProduct({2, 3})).toString() == "ℤ/6");
    CHECK(structure_of(example::CyclicProduct({2, 4, 3})).toString() == "ℤ/2 ⊕ ℤ/12");
    CHECK(structure_of(example::CyclicProduct({2, 2, 2})).toString() == "ℤ/2 ⊕ ℤ/2 ⊕ ℤ/2");
    CHECK(structure_of(example::CyclicProduct({6, 4})).toString() == "ℤ/2 ⊕ ℤ/12");
    CHECK(structure_of(example::CyclicProduct({})).toString() == "0");
    CHECK_THROWS_AS(structure_of(example::QuaternionGroup()), std::invalid_argument);   // Q₈ is not abelian
    std::mt19937 rng(7);   // a product of cyclic groups is the group of its moduli's invariant factors
    for (int t = 0; t < 20; ++t) {
        std::vector<long long> moduli;
        std::vector<BigInteger> orders;
        for (std::size_t k = 1 + rng() % 3; k > 0; --k) {
            moduli.push_back(1 + static_cast<long long>(rng() % 6));
            orders.push_back(BigInteger(moduli.back()));
        }
        CHECK(structure_of(example::CyclicProduct(moduli)) == G(0, orders));
    }
}

TEST_CASE("every abelian group of order n: a product of partition numbers") {
    CHECK(abelian_groups_of_order(1).size() == 1);
    CHECK(abelian_groups_of_order(4).size() == 2);     // ℤ/4, ℤ/2 ⊕ ℤ/2
    CHECK(abelian_groups_of_order(8).size() == 3);     // p(3)
    CHECK(abelian_groups_of_order(16).size() == 5);    // p(4)
    CHECK(abelian_groups_of_order(72).size() == 6);    // 2^3 3^2: p(3) p(2)
    CHECK(abelian_groups_of_order(30).size() == 1);    // square-free: only cyclic
    const auto order12 = abelian_groups_of_order(12);
    REQUIRE(order12.size() == 2);
    CHECK(order12[0].toString() == "ℤ/12");
    CHECK(order12[1].toString() == "ℤ/2 ⊕ ℤ/6");
    for (const auto& g : abelian_groups_of_order(360)) CHECK(g.order() == BigInteger(360));
    CHECK_THROWS_AS(abelian_groups_of_order(0), std::invalid_argument);
}

namespace {
BigInteger determinant(const IntegerMatrix& a) {   // cofactor expansion, for the small minors here
    if (a.size() == 1) return a[0][0];
    BigInteger det(0);
    for (std::size_t j = 0; j < a.size(); ++j) {
        IntegerMatrix minor;
        for (std::size_t i = 1; i < a.size(); ++i) {
            std::vector<BigInteger> row;
            for (std::size_t c = 0; c < a.size(); ++c)
                if (c != j) row.push_back(a[i][c]);
            minor.push_back(row);
        }
        const BigInteger term = a[0][j] * determinant(minor);
        det = j % 2 == 0 ? det + term : det - term;
    }
    return det;
}
BigInteger gcd_of_minors(const IntegerMatrix& a, std::size_t k) {
    const std::size_t m = a.size(), n = a[0].size();
    BigInteger g(0);
    std::vector<std::size_t> rows, cols;
    std::function<void(std::size_t)> pick_cols;
    std::function<void(std::size_t)> pick_rows = [&](std::size_t from) {
        if (rows.size() == k) {
            pick_cols(0);
            return;
        }
        for (std::size_t i = from; i < m; ++i) {
            rows.push_back(i);
            pick_rows(i + 1);
            rows.pop_back();
        }
    };
    pick_cols = [&](std::size_t from) {
        if (cols.size() == k) {
            IntegerMatrix minor;
            for (std::size_t i : rows) {
                std::vector<BigInteger> row;
                for (std::size_t j : cols) row.push_back(a[i][j]);
                minor.push_back(row);
            }
            g = gcd(g, determinant(minor));
            return;
        }
        for (std::size_t j = from; j < n; ++j) {
            cols.push_back(j);
            pick_cols(j + 1);
            cols.pop_back();
        }
    };
    pick_rows(0);
    return g;
}
} // namespace
