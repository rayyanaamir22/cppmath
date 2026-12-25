// The revised group layer: one Group interface, with FiniteGroup (discrete) and LieGroup (continuous) under it,
// and generic algorithms that work on both.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <random>
#include <stdexcept>
#include "cppmath/abstract_algebra/group/GroupAlgorithms.hpp"
#include "cppmath/abstract_algebra/group/SymmetricGroup3.hpp"
#include "cppmath/abstract_algebra/lie/Heisenberg.hpp"
#include "cppmath/abstract_algebra/lie/Rotation.hpp"
#include "cppmath/abstract_algebra/quaternion/Quaternions.hpp"

using namespace cppmath::abstract_algebra;
using namespace cppmath::abstract_algebra::example;
using cppmath::linalg::Vector;
using Q = Quaternion;

namespace {
std::mt19937 rng(1);
double uniform(double lo, double hi) { return std::uniform_real_distribution<double>(lo, hi)(rng); }
}

TEST_CASE("finite groups: S3 (GroupElement objects) and Q8 (plain values)") {
    const auto group = std::make_shared<SymmetricGroup3>();
    const SymmetricGroup3& s3 = *group;
    const auto all = s3.elements();
    CHECK(check_group_axioms(s3, all));
    CHECK(s3.center().size() == 1);                       // only the identity
    const auto classes = s3.conjugacy_classes();
    CHECK(classes.size() == 3);                           // identity, transpositions, 3-cycles
    std::size_t total = 0;
    for (const auto& c : classes) total += c.size();
    CHECK(total == 6);
    std::size_t orders[4] = {0, 0, 0, 0};
    for (const auto& a : all) ++orders[s3.element_order(a)];
    CHECK(orders[1] == 1);
    CHECK(orders[2] == 3);
    CHECK(orders[3] == 2);
    for (const auto& a : all) {
        CHECK(s3.equal(power(s3, a, static_cast<long long>(s3.element_order(a))), s3.identity()));
        CHECK(s3.equal(power(s3, a, -1), s3.inverse(a)));
        CHECK(s3.equal(power(s3, a, 7), s3.compose(power(s3, a, 3), power(s3, a, 4))));
    }

    QuaternionGroup q8;
    CHECK(check_group_axioms(q8, q8.elements()));
    const auto centre = q8.center();
    REQUIRE(centre.size() == 2);                          // {1, -1}
    CHECK(q8.conjugacy_classes().size() == 5);            // {1}, {-1}, {±i}, {±j}, {±k}
    CHECK(q8.element_order(Q::i()) == 4);
    CHECK(q8.element_order(Q(-1)) == 2);
    CHECK(commutator(q8, Q::i(), Q::j()) == Q(-1));
    CHECK(conjugate(q8, Q::i(), Q::j()) == -Q::j());
    CHECK_THROWS_AS(q8.element_order(Q(2)), std::invalid_argument);
}

TEST_CASE("Lie groups satisfy the axioms on random samples") {
    SO2 so2;
    std::vector<double> angles;
    for (int n = 0; n < 8; ++n) angles.push_back(uniform(-10, 10));
    CHECK(check_group_axioms(so2, angles));
    CHECK(so2.is_abelian());

    SO3 so3;
    std::vector<cppmath::geometry::Matrix3> rotations;
    for (int n = 0; n < 6; ++n) rotations.push_back(so3.exp(Vector{uniform(-2, 2), uniform(-2, 2), uniform(-2, 2)}));
    CHECK(check_group_axioms(so3, rotations));
    CHECK(check_group_axioms(so3, so3.elements()));
    CHECK_FALSE(so3.is_abelian());

    UnitQuaternions su2;
    std::vector<Q> units;
    for (int n = 0; n < 6; ++n) units.push_back(Q(uniform(-1, 1), uniform(-1, 1), uniform(-1, 1), uniform(-1, 1)).normalized());
    CHECK(check_group_axioms(su2, units));
    CHECK(check_group_axioms(su2, su2.elements()));

    HeisenbergGroup h;
    CHECK(check_group_axioms(h, h.elements()));
    CHECK(h.equal(commutator(h, h.exp({1, 0, 0}), h.exp({0, 1, 0})), h.exp({0, 0, 1})));   // the centre is hit
    CHECK_FALSE(h.is_abelian());

    // the axiom checker notices a non-group
    CHECK_FALSE(check_group_axioms(su2, {Q(2)}));
}

TEST_CASE("generic algorithms agree across representations") {
    // A rotation and its quaternion: powers, commutators and conjugates computed in SO(3) and in SU(2) agree.
    SO3 so3;
    UnitQuaternions su2;
    const Vector a{0.3, -1.1, 0.4}, b{-0.7, 0.2, 0.9};
    const auto ra = so3.exp(a), rb = so3.exp(b);
    const Q qa = su2.exp(su2.algebra().scale(0.5, Q::pure(a))), qb = su2.exp(su2.algebra().scale(0.5, Q::pure(b)));
    for (long long n : {-3, -1, 0, 2, 5}) CHECK(so3.equal(power(so3, ra, n), power(su2, qa, n).to_matrix()));
    CHECK(so3.equal(commutator(so3, ra, rb), commutator(su2, qa, qb).to_matrix()));
    CHECK(so3.equal(conjugate(so3, ra, rb), conjugate(su2, qa, qb).to_matrix()));
}

TEST_CASE("homomorphisms and kernels of finite groups") {
    const auto group = std::make_shared<SymmetricGroup3>();
    const SymmetricGroup3& s3 = *group;
    QuaternionGroup q8;
    // the sign of a permutation, into {1, -1} inside Q₈
    const auto sign = [](const SymmetricGroup3Element& p) {
        const auto& v = p.permutation();
        int inversions = 0;
        for (int i = 0; i < 3; ++i)
            for (int j = i + 1; j < 3; ++j) inversions += v[i] > v[j];
        return inversions % 2 ? Q(-1) : Q(1);
    };
    CHECK(is_homomorphism(s3, q8, sign, s3.elements()));
    CHECK(kernel(s3, q8, sign).size() == 3);              // the alternating group A₃
    const auto not_hom = [](const SymmetricGroup3Element& p) { return p.permutation()[0] == 0 ? Q(1) : Q::i(); };
    CHECK_FALSE(is_homomorphism(s3, q8, not_hom, s3.elements()));
    // conjugation by a fixed element is a homomorphism (an inner automorphism) with trivial kernel
    const auto g = q8.elements()[2];
    const auto inner = [&](const Q& a) { return conjugate(q8, g, a); };
    CHECK(is_homomorphism(q8, q8, inner, q8.elements()));
    CHECK(kernel(q8, q8, inner).size() == 1);
}
