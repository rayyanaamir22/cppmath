#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <limits>
#include <random>
#include <stdexcept>
#include "cppmath/sets/EmptySet.hpp"
#include "cppmath/sets/FiniteSet.hpp"
#include "cppmath/sets/IntersectionSet.hpp"
#include "cppmath/sets/IntervalSet.hpp"
#include "cppmath/sets/PredicateSet.hpp"
#include "cppmath/sets/UnionSet.hpp"
#include "cppmath/sets/UniversalSet.hpp"
#include "cppmath/sets/normal_form.hpp"

using namespace cppmath::sets;

namespace {
// A random set with integer endpoints, so every question is settled by testing integers and half-integers.
std::unique_ptr<Set> random_set(std::mt19937& rng, int depth) {
    auto pick = [&](unsigned n) { return static_cast<int>(rng() % n); };
    if (depth == 0) switch (pick(6)) {
        case 0: return EmptySet::instance().clone();
        case 1: return UniversalSet::instance().clone();
        case 2: { std::vector<double> v; for (int n = pick(4); n > 0; --n) v.push_back(pick(8)); return std::make_unique<FiniteSet>(v); }
        case 3: { const double inf = std::numeric_limits<double>::infinity();
                  return pick(2) ? std::make_unique<IntervalSet>(-inf, pick(8), false, pick(2)) : std::make_unique<IntervalSet>(pick(8), inf, pick(2), false); }
        default: return std::make_unique<IntervalSet>(pick(8), pick(8), pick(2), pick(2));   // sometimes empty or reversed
    }
    auto a = random_set(rng, depth - 1), b = random_set(rng, depth - 1);
    if (pick(2)) return std::make_unique<UnionSet>(std::move(a), std::move(b));
    return std::make_unique<IntersectionSet>(std::move(a), std::move(b));
}
std::vector<double> probes() {
    std::vector<double> v;
    for (double x = -2; x <= 10; x += 0.5) v.push_back(x);
    return v;
}
bool same_points(const Set& a, const Set& b) {
    for (double x : probes()) if (a.contains(x) != b.contains(x)) return false;
    return true;
}
}

TEST_CASE("the normal form has the same elements and decides equality, inclusion and difference") {
    std::mt19937 rng(11);
    for (int i = 0; i < 3000; ++i) {
        auto a = random_set(rng, i % 4), b = random_set(rng, (i / 4) % 4);
        INFO("a = " << a->toString() << "   b = " << b->toString());
        auto pieces = normalize(*a);
        auto rebuilt = from_pieces(pieces);
        CHECK(same_points(*rebuilt, *a));
        CHECK(normalize(*rebuilt) == pieces);
        for (std::size_t k = 1; k < pieces.size(); ++k) CHECK(pieces[k - 1].upper <= pieces[k].lower);

        CHECK(equivalent(*a, *b) == same_points(*a, *b));
        bool subset = true;
        for (double x : probes()) if (a->contains(x) && !b->contains(x)) subset = false;
        CHECK(is_subset(*a, *b) == subset);
        auto d = difference(*a, *b);
        for (double x : probes()) CHECK(d->contains(x) == (a->contains(x) && !b->contains(x)));

        auto elements = finite_elements(*a);
        double count = 0;
        for (double x : probes()) count += a->contains(x);
        if (elements) {
            CHECK(static_cast<double>(elements->size()) == count);
            for (double x : *elements) CHECK(a->contains(x));
            CHECK(cardinality(*a) == count);
        } else {
            CHECK(cardinality(*a) == std::numeric_limits<double>::infinity());
        }
        // complement laws, on the objects' own complement()
        CHECK(equivalent(*a->complement()->complement(), *a));
        CHECK(equivalent(*UnionSet(a->clone(), a->complement()).clone(), UniversalSet::instance()));
    }
}

TEST_CASE("different descriptions of one set are equivalent") {
    CHECK(equivalent(FiniteSet({1}), *IntervalSet::closed(1, 1)));
    CHECK(equivalent(UnionSet(IntervalSet::closed(0, 1), IntervalSet::open(1, 2)), *IntervalSet::closed_open(0, 2)));
    CHECK(equivalent(*IntervalSet::all_real(), UniversalSet::instance()));
    CHECK(equivalent(*IntervalSet::open(1, 1), EmptySet::instance()));
    CHECK_FALSE(equivalent(UnionSet(IntervalSet::open(0, 1), IntervalSet::open(1, 2)), *IntervalSet::open(0, 2)));
    CHECK(from_pieces(normalize(FiniteSet({3, 1, 2})))->toString() == "{1, 2, 3}");
}

TEST_CASE("PredicateSet") {
    PredicateSet positive(UniversalSet::instance().clone(), [](double x) { return x > 0; }, "{x in ℝ | (x > 0)}");
    CHECK(positive.contains(1));
    CHECK_FALSE(positive.contains(-1));
    CHECK(positive.complement()->contains(-1));
    CHECK_FALSE(positive.complement()->contains(1));
    CHECK(positive.set_union(FiniteSet({-5}))->contains(-5));
    CHECK_FALSE(positive.intersect(*IntervalSet::closed(2, 3))->contains(1));
    CHECK(positive.clone()->equals(positive));
    CHECK_FALSE(positive.equals(UniversalSet::instance()));
    CHECK(positive.toString() == "{x in ℝ | (x > 0)}");
    CHECK_THROWS_AS(normalize(positive), std::invalid_argument);
    CHECK_FALSE(finite_elements(positive).has_value());
    CHECK(finite_elements(*positive.intersect(FiniteSet({-1, 2})))->size() == 1);
    CHECK(is_subset(FiniteSet({1, 2}), positive));
    CHECK_FALSE(difference(*IntervalSet::closed(-1, 1), positive)->contains(0.5));
    CHECK(difference(*IntervalSet::closed(-1, 1), positive)->contains(-0.5));
    CHECK_THROWS_AS(PredicateSet(nullptr, [](double) { return true; }, ""), std::invalid_argument);
}
