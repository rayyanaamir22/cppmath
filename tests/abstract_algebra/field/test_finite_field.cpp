#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/abstract_algebra/field/FiniteField.hpp"
#include <memory>
#include <set>

using namespace cppmath::abstract_algebra::example;

TEST_CASE("FiniteField basic properties") {
    auto field = std::make_shared<FiniteField>(7);
    auto elems = field->elements();
    REQUIRE(elems.size() == 7);
    std::set<int> seen;
    for (const auto& e : elems) {
        seen.insert(e.residue());
    }
    for (int i = 0; i < 7; ++i) {
        CHECK(seen.count(i) == 1);
    }
}

TEST_CASE("Addition and multiplication closure") {
    auto field = std::make_shared<FiniteField>(7);
    auto elems = field->elements();
    for (const auto& a : elems) {
        for (const auto& b : elems) {
            auto sum = a.add(b, *field);
            auto prod = a.multiply(b, *field);
            CHECK(field->contains(sum));
            CHECK(field->contains(prod));
        }
    }
}

TEST_CASE("Additive and multiplicative identity") {
    auto field = std::make_shared<FiniteField>(7);
    auto elems = field->elements();
    auto zero = FiniteFieldElement(field, 0);
    auto one = FiniteFieldElement(field, 1);
    for (const auto& a : elems) {
        CHECK(a.add(zero, *field).residue() == a.residue());
        CHECK(a.multiply(one, *field).residue() == a.residue());
    }
    // the structure reports the same two identities (more cases in test_structures)
    CHECK(field->identity().residue() == 0);
    CHECK(field->one().residue() == 1);
}

TEST_CASE("Additive inverses") {
    auto field = std::make_shared<FiniteField>(7);
    auto elems = field->elements();
    auto zero = FiniteFieldElement(field, 0);
    for (const auto& a : elems) {
        bool found = false;
        for (const auto& b : elems) {
            if (a.add(b, *field).residue() == 0) found = true;
        }
        CHECK(found);
    }
}

TEST_CASE("Multiplicative inverses (except zero)") {
    auto field = std::make_shared<FiniteField>(7);
    auto elems = field->elements();
    for (const auto& a : elems) {
        if (a.residue() == 0) continue;
        bool found = false;
        for (const auto& b : elems) {
            if (a.multiply(b, *field).residue() == 1) found = true;
        }
        CHECK(found);
    }
}

TEST_CASE("Addition and multiplication commutativity") {
    auto field = std::make_shared<FiniteField>(7);
    auto elems = field->elements();
    for (const auto& a : elems) {
        for (const auto& b : elems) {
            CHECK(a.add(b, *field).residue() == b.add(a, *field).residue());
            CHECK(a.multiply(b, *field).residue() == b.multiply(a, *field).residue());
        }
    }
}

TEST_CASE("Addition and multiplication associativity") {
    auto field = std::make_shared<FiniteField>(7);
    auto elems = field->elements();
    for (const auto& a : elems) {
        for (const auto& b : elems) {
            for (const auto& c : elems) {
                int ab_c = a.add(b, *field).add(c, *field).residue();
                int a_bc = a.add(b.add(c, *field), *field).residue();
                CHECK(ab_c == a_bc);
                if (a.residue() != 0 && b.residue() != 0 && c.residue() != 0) {
                    int ab_c_m = a.multiply(b, *field).multiply(c, *field).residue();
                    int a_bc_m = a.multiply(b.multiply(c, *field), *field).residue();
                    CHECK(ab_c_m == a_bc_m);
                }
            }
        }
    }
}

TEST_CASE("Distributivity") {
    auto field = std::make_shared<FiniteField>(7);
    auto elems = field->elements();
    for (const auto& a : elems) {
        for (const auto& b : elems) {
            for (const auto& c : elems) {
                int left = a.multiply(b.add(c, *field), *field).residue();
                int right = a.multiply(b, *field).add(a.multiply(c, *field), *field).residue();
                CHECK(left == right);
            }
        }
    }
} 