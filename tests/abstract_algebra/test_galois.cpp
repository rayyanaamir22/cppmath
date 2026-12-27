#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"

#include "cppmath/abstract_algebra/galois/GaloisGroup.hpp"
#include "cppmath/abstract_algebra/galois/SplittingAlgebra.hpp"
#include "cppmath/algebra/expression.hpp"
#include "cppmath/algebra/resultant.hpp"
#include "cppmath/core/Printer.hpp"
#include <set>

using namespace cppmath;
using namespace cppmath::abstract_algebra;
using algebra::RationalPolynomial;
using number_theory::BigInteger;
using number_theory::BigRational;

namespace {
// The polynomial with these integer coefficients, constant term first.
RationalPolynomial poly(std::initializer_list<long long> c) {
    std::vector<BigRational> v;
    for (long long k : c) v.emplace_back(k);
    return RationalPolynomial(std::move(v));
}

// Every cycle type Frobenius showed is the type of some element of the group found (Dedekind).
void check_dedekind(const GaloisGroup& g) {
    REQUIRE(g.group);
    std::set<CycleType> types;
    for (const Permutation& p : g.group->elements()) types.insert(p.cycle_type());
    for (const auto& [type, count] : g.cycle_types) CHECK(types.count(type) == 1);
}
} // namespace

TEST_CASE("resultants and discriminants") {
    SUBCASE("quadratic and cubic formulas") {
        CHECK(algebra::discriminant(poly({3, 5, 1})) == BigRational(25 - 12));          // b² − 4c
        CHECK(algebra::discriminant(poly({2, -3, 0, 1})) == BigRational(4 * 27 - 27 * 4));  // −4p³ − 27q² = 0: x = 1 is double
        CHECK(algebra::discriminant(poly({1, 1, 0, 1})) == BigRational(-4 - 27));
        CHECK(algebra::discriminant(poly({5, 2})) == BigRational(1));
        CHECK(algebra::discriminant(poly({-2, 0, 0, 0, 1})) == BigRational(-2048));  // 256 d³ for x⁴ + d
    }
    SUBCASE("non-monic: lc^(2n−2) ∏ (αᵢ − αⱼ)²") {
        // 2(x − 1)(x − 3) = 2x² − 8x + 6: 2² · (1 − 3)² = 16 = 64 − 48
        CHECK(algebra::discriminant(poly({6, -8, 2})) == BigRational(16));
    }
    SUBCASE("resultants") {
        CHECK(algebra::resultant(poly({2, -3, 1}), poly({-2, 1})) == BigRational(0));   // common root 2
        CHECK(algebra::resultant(poly({-2, 0, 1}), poly({-3, 0, 1})) == BigRational(1));  // ∏ (2 − 3) over ±√2
        CHECK(algebra::resultant(poly({7}), poly({1, 0, 1})) == BigRational(49));
        // antisymmetry: res(b, a) = (−1)^(deg a deg b) res(a, b)
        const auto a = poly({1, 2, 0, 1}), b = poly({-1, 0, 3});
        CHECK(algebra::resultant(a, b) == -algebra::resultant(b, a) * BigRational(-1));
    }
    CHECK_THROWS_AS(algebra::discriminant(poly({4})), std::invalid_argument);
}

TEST_CASE("the splitting algebra") {
    const SplittingAlgebra A(poly({1, -3, 0, 1}));   // x³ − 3x + 1
    CHECK(A.degree() == 3);
    CHECK(A.dimension() == 6);
    const auto x0 = A.root(0), x1 = A.root(1), x2 = A.root(2);
    SUBCASE("symmetric functions are the coefficients") {
        CHECK(A.as_rational(A.add(x0, A.add(x1, x2))) == BigRational(0));
        CHECK(A.as_rational(A.multiply(x0, A.multiply(x1, x2))) == BigRational(-1));
        const auto e2 = A.add(A.multiply(x0, x1), A.add(A.multiply(x0, x2), A.multiply(x1, x2)));
        CHECK(A.as_rational(e2) == BigRational(-3));
        CHECK_FALSE(A.as_rational(x0));
    }
    SUBCASE("each root satisfies f") {
        const auto cube = A.multiply(x1, A.multiply(x1, x1));
        CHECK(A.as_rational(A.add(A.subtract(cube, A.add(x1, A.add(x1, x1))), A.constant(BigRational(1)))) == BigRational(0));
    }
    SUBCASE("the action is a left action") {
        const auto s = Permutation::from_cycles(3, {{0, 1}}), t = Permutation::from_cycles(3, {{1, 2}});
        const auto theta = A.add(A.multiply(x0, x0), x1);
        CHECK(A.permute(A.permute(theta, t), s) == A.permute(theta, s * t));
        CHECK(A.permute(x0, s) == x1);
    }
    SUBCASE("resolvents") {
        CHECK(A.resolvent(x0) == poly({1, -3, 0, 1}));   // the roots themselves
        CHECK(A.orbit(A.add(x0, x1)).size() == 3);
        // x0 + x1 = −x2, so its resolvent has roots −αᵢ: −f(−y) = y³ − 3y − 1
        CHECK(A.resolvent(A.add(x0, x1)) == poly({-1, -3, 0, 1}));
    }
    CHECK(A.toString(A.add(A.multiply(x0, x1), A.constant(BigRational(-2)))) == "x0*x1 - 2");
    CHECK_THROWS_AS(A.root(3), std::out_of_range);
    CHECK_THROWS_AS(SplittingAlgebra(poly({3})), std::invalid_argument);
}

TEST_CASE("Galois groups up to degree 5") {
    struct Case {
        RationalPolynomial f;
        const char* name;
        long long order;
        bool solvable;
    };
    const std::vector<Case> cases = {
        {poly({-7, 2}), "C1", 1, true},
        {poly({-2, 0, 1}), "C2", 2, true},
        {poly({1, -3, 0, 1}), "A3", 3, true},                   // disc 81
        {poly({-2, 0, 0, 1}), "S3", 6, true},                   // ∛2
        {poly({1, 0, 0, 0, 1}), "V4", 4, true},                 // ζ₈
        {poly({1, 0, -10, 0, 1}), "V4", 4, true},               // √2 + √3
        {poly({1, 1, 1, 1, 1}), "C4", 4, true},                 // Φ₅
        {poly({2, 0, -4, 0, 1}), "C4", 4, true},                // √(2 ± √2)
        {poly({-2, 0, 0, 0, 1}), "D4", 8, true},                // ∜2
        {poly({12, 8, 0, 0, 1}), "A4", 12, true},
        {poly({-1, -1, 0, 0, 1}), "S4", 24, true},
        {poly({1, 3, -3, -4, 1, 1}), "C5", 5, true},            // 2cos(2π/11)
        {poly({12, -5, 0, 0, 0, 1}), "D5", 10, true},
        {poly({-2, 0, 0, 0, 0, 1}), "F20", 20, true},           // ⁵√2
        {poly({12, 15, 0, 0, 0, 1}), "F20", 20, true},
        {poly({16, 20, 0, 0, 0, 1}), "A5", 60, false},
        {poly({-1, -1, 0, 0, 0, 1}), "S5", 120, false},
    };
    for (const Case& c : cases) {
        CAPTURE(core::pretty(*algebra::to_expression(c.f, "x")));
        const GaloisGroup g = galois_group(c.f);
        CHECK(g.name == c.name);
        CHECK(g.order == BigInteger(c.order));
        CHECK(g.proven);
        REQUIRE(g.group);
        CHECK(g.group->elements().size() == static_cast<std::size_t>(c.order));
        CHECK(g.group->is_transitive());
        CHECK(g.solvable == c.solvable);
        CHECK_FALSE(g.reasons.empty());
        check_dedekind(g);
    }
}

TEST_CASE("Galois groups don't depend on scaling") {
    // 3x⁵ − 3x − 3 and x⁵/2 − 1: the same roots as x⁵ − x − 1 and x⁵ − 2.
    CHECK(galois_group(poly({-3, -3, 0, 0, 0, 3})).name == "S5");
    std::vector<BigRational> half{BigRational(-1), 0, 0, 0, 0, BigRational(BigInteger(1), BigInteger(2))};
    CHECK(galois_group(RationalPolynomial(half)).name == "F20");
    // x ↦ x/3 in x³ − 2: 27x³ − 2... as x³ − 2/27, still S3; and x⁴ + 1/16 (roots ζ₈/2) is still V4
    std::vector<BigRational> c{BigRational(BigInteger(1), BigInteger(16)), 0, 0, 0, 1};
    CHECK(galois_group(RationalPolynomial(c)).name == "V4");
}

TEST_CASE("Frobenius cycle types") {
    // x⁴ + 1 splits completely mod p ≡ 1 (mod 8), and into two quadratics otherwise.
    const auto types = frobenius_cycle_types(poly({1, 0, 0, 0, 1}), 50);
    std::size_t total = 0;
    for (const auto& [type, count] : types) {
        total += count;
        CHECK((type == CycleType{1, 1, 1, 1} || type == CycleType{2, 2}));
    }
    CHECK(total == 50);
    CHECK_THROWS_AS(frobenius_cycle_types(poly({1, 2, 1}), 10), std::invalid_argument);   // (x + 1)²
}

TEST_CASE("Galois groups of higher degree") {
    SUBCASE("S7, proven by Jordan's theorem") {
        const GaloisGroup g = galois_group(poly({-1, -1, 0, 0, 0, 0, 0, 1}));
        CHECK(g.name == "S7");
        CHECK(g.proven);
        CHECK(g.order == BigInteger(5040));
        CHECK(g.solvable == false);
        REQUIRE(g.group);
        CHECK(g.group->elements().size() == 5040);
    }
    SUBCASE("S6") {
        const GaloisGroup g = galois_group(poly({1, 1, 0, 0, 0, 0, 1}));
        CHECK(g.name == "S6");
        CHECK(g.proven);
    }
    SUBCASE("a small group is only estimated") {
        const GaloisGroup g = galois_group(poly({1, 1, 1, 1, 1, 1, 1}));   // Φ₇, group C₆
        CHECK(g.name == "unknown");
        CHECK_FALSE(g.proven);
        CHECK_FALSE(g.solvable.has_value());
        for (const auto& [type, count] : g.cycle_types) {
            // C₆ acting regularly: every element has all cycles of one length
            CHECK(std::set<std::size_t>(type.begin(), type.end()).size() == 1);
        }
    }
    SUBCASE("PSL(2, 7), of order 168, is not mistaken for A7") {
        const GaloisGroup g = galois_group(poly({3, -7, 0, 0, 0, 0, 0, 1}));   // Trinks' polynomial
        CHECK(g.name == "unknown");
        CHECK_FALSE(g.proven);
    }
}

TEST_CASE("galois_group needs an irreducible polynomial") {
    CHECK_THROWS_AS(galois_group(poly({2, -3, 1})), std::invalid_argument);   // (x − 1)(x − 2)
    CHECK_THROWS_AS(galois_group(poly({5})), std::invalid_argument);
}
