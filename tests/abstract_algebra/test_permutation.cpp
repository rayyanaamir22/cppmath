#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/abstract_algebra/group/AbelianGroup.hpp"
#include "cppmath/abstract_algebra/group/GroupAlgorithms.hpp"
#include "cppmath/abstract_algebra/group/PermutationGroup.hpp"
#include <random>
#include <stdexcept>

using namespace cppmath::abstract_algebra;
using P = Permutation;
using G = PermutationGroup;

TEST_CASE("permutations: products, inverses, cycles, order and sign") {
    const P a = P::from_cycles(5, {{0, 1, 2}});   // (0 1 2)
    const P b = P::from_cycles(5, {{0, 1}});      // (0 1)
    CHECK(a.toString() == "(0 1 2)");
    CHECK((a * b).toString() == "(0 2)");         // b first: 0 -> 1 -> 2, 1 -> 0 -> 1, 2 -> 2 -> 0
    CHECK((a * b)(0) == a(b(0)));
    CHECK((a * a.inverse()).is_identity());
    CHECK(P::identity(4).toString() == "()");
    const P c = P::from_cycles(6, {{0, 1}, {2, 3, 4}});
    CHECK(c.cycle_type() == std::vector<std::size_t>{3, 2, 1});
    CHECK(c.order() == 6);
    CHECK(c.sign() == -1);                        // a transposition times a 3-cycle
    CHECK(a.sign() == 1);
    CHECK(P::from_cycles(3, {{0, 1}, {1, 2}}) == P::from_cycles(3, {{0, 1}}) * P::from_cycles(3, {{1, 2}}));
    CHECK_THROWS_AS(P({0, 0, 1}), std::invalid_argument);
    CHECK_THROWS_AS(P::from_cycles(3, {{0, 3}}), std::invalid_argument);
    CHECK_THROWS_AS(a * P::identity(4), std::invalid_argument);

    std::mt19937 rng(43);   // the sign is a homomorphism, and the order is the order in the group
    for (int t = 0; t < 200; ++t) {
        std::vector<std::size_t> x(6), y(6);
        for (std::size_t i = 0; i < 6; ++i) x[i] = y[i] = i;
        std::shuffle(x.begin(), x.end(), rng);
        std::shuffle(y.begin(), y.end(), rng);
        const P p(x), q(y);
        CHECK((p * q).sign() == p.sign() * q.sign());
        P power = p;
        for (unsigned long long k = 1; k < p.order(); ++k) {
            CHECK_FALSE(power.is_identity());
            power = power * p;
        }
        CHECK(power.is_identity());
    }
}

TEST_CASE("the standard groups and their orders") {
    CHECK(G::symmetric(4).order() == 24);
    CHECK(G::alternating(4).order() == 12);
    CHECK(G::cyclic(5).order() == 5);
    CHECK(G::dihedral(4).order() == 8);
    CHECK(G::symmetric(1).order() == 1);
    CHECK(G::symmetric(5).name() == "S_5");
    for (const auto& p : G::alternating(5).elements()) CHECK(p.sign() == 1);
    CHECK(G::alternating(4).is_subgroup_of(G::symmetric(4)));
    CHECK(G::alternating(4).index_in(G::symmetric(4)) == 2);
    CHECK(G::cyclic(4).is_abelian());
    CHECK_FALSE(G::dihedral(4).is_abelian());
    CHECK(check_group_axioms(G::dihedral(5), G::dihedral(5).elements()));
    CHECK_THROWS_AS(G::symmetric(10), std::invalid_argument);   // 10! elements is too many to list
    CHECK_THROWS_AS(G(3, {P::identity(4)}), std::invalid_argument);
}

TEST_CASE("orbits and stabilisers: |G| = |orbit| * |stabiliser|") {
    const G g(6, {P::from_cycles(6, {{0, 1, 2}}), P::from_cycles(6, {{3, 4}})});
    CHECK(g.orbits() == std::vector<std::vector<std::size_t>>{{0, 1, 2}, {3, 4}, {5}});
    CHECK_FALSE(g.is_transitive());
    CHECK(G::symmetric(5).is_transitive());
    for (const G& h : {G::symmetric(4), G::dihedral(5), G::alternating(5), g})
        for (std::size_t x = 0; x < h.degree(); ++x)
            CHECK(h.order() == h.orbit(x).size() * h.stabilizer(x).order());   // the orbit-stabiliser theorem
    CHECK(G::symmetric(4).stabilizer(0).order() == 6);                        // a copy of S_3
}

TEST_CASE("subgroups, Lagrange, and normal subgroups") {
    const G s3 = G::symmetric(3), s4 = G::symmetric(4);
    CHECK(s3.subgroups().size() == 6);
    const auto subs = s4.subgroups();
    CHECK(subs.size() == 30);                                 // S_4 has 30 subgroups
    for (const auto& h : subs) CHECK(s4.order() % h.order() == 0);   // Lagrange
    const auto normal = s4.normal_subgroups();
    REQUIRE(normal.size() == 4);                              // 1, V_4, A_4, S_4
    CHECK(normal[0].order() == 1);
    CHECK(normal[1].order() == 4);
    CHECK(normal[2] == G::alternating(4));
    CHECK(normal[3] == s4);
    CHECK_FALSE(s4.stabilizer(0).is_normal_in(s4));
    CHECK(G::cyclic(4).subgroups().size() == 3);              // one per divisor of 4
    CHECK_THROWS_AS(G::symmetric(6).subgroups(), std::invalid_argument);
}

TEST_CASE("quotient groups G/N") {
    const G s4 = G::symmetric(4);
    const G v4(4, {P::from_cycles(4, {{0, 1}, {2, 3}}), P::from_cycles(4, {{0, 2}, {1, 3}})});
    REQUIRE(v4.is_normal_in(s4));
    const QuotientGroup q(s4, v4);
    CHECK(q.order() == 6);                                    // S_4 / V_4 ≅ S_3
    CHECK(q.elements().size() == 6);
    CHECK_FALSE(q.is_abelian());
    CHECK(check_group_axioms(q, q.elements()));
    // S_3 / A_3 is abelian of order 2: the fundamental theorem of abelian groups names it
    const QuotientGroup sign(G::symmetric(3), G::alternating(3));
    CHECK(sign.is_abelian());
    CHECK(structure_of(sign).toString() == "ℤ/2");
    CHECK(structure_of(QuotientGroup(G::cyclic(6), G(6, {P::from_cycles(6, {{0, 2, 4}, {1, 3, 5}})}))).toString() == "ℤ/2");
    CHECK_THROWS_AS(QuotientGroup(s4, s4.stabilizer(0)), std::invalid_argument);   // not normal
}

TEST_CASE("the derived series and solvability") {
    const auto series = G::symmetric(4).derived_series();   // S_4 > A_4 > V_4 > 1
    REQUIRE(series.size() == 4);
    CHECK(series[1] == G::alternating(4));
    CHECK(series[2].order() == 4);
    CHECK(series[3].order() == 1);
    CHECK(G::symmetric(4).is_solvable());
    CHECK(G::dihedral(6).is_solvable());
    CHECK(G::symmetric(3).commutator_subgroup() == G::alternating(3));
    CHECK(G::cyclic(7).commutator_subgroup().order() == 1);   // abelian: trivial commutators
    // S_5 > A_5, and A_5 is perfect: the series stops there, so S_5 is not solvable (no quintic formula)
    const auto s5 = G::symmetric(5).derived_series();
    REQUIRE(s5.size() == 2);
    CHECK(s5[1] == G::alternating(5));
    CHECK_FALSE(G::symmetric(5).is_solvable());
    CHECK_FALSE(G::alternating(5).is_solvable());
}
