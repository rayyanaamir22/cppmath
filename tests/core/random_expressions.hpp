// Random well-sorted expressions over the standard vocabulary, for the printers' round-trip tests.
// Variables: x and θ (Real), p (Bool), A (Set), f (Function); declare them with the parser's SortDeclarations.
#pragma once
#include <random>
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Sort.hpp"

namespace test_support {
using namespace cppmath::core;
using namespace cppmath::core::build;

// A random expression of the given sort.
inline ExprPtr random_expr(std::mt19937& rng, const Sort& sort, int depth) {
    auto sub = [&](const Sort& s) { return random_expr(rng, s, depth - 1); };
    auto pick = [&](unsigned n) { return static_cast<unsigned>(rng()) % n; };
    const Sort R = Sort::Real(), B = Sort::Bool(), St = Sort::Set();
    if (sort == R) {
        if (depth == 0) switch (pick(5)) {
            case 0: return num(static_cast<double>(pick(9)));
            case 1: return num(0.1 * pick(9));
            case 2: return pi();
            case 3: return var("θ");
            default: return var("x");
        }
        switch (pick(16)) {
            case 0: return add(sub(R), sub(R));
            case 1: return build::sub(sub(R), sub(R));
            case 2: return mul(sub(R), sub(R));
            case 3: return div(sub(R), sub(R));
            case 4: return pow(sub(R), sub(R));
            case 5: return neg(sub(R));
            case 6: return factorial(sub(R));
            case 7: return sin(sub(R));
            case 8: return sum("x", sub(R), sub(R), sub(R));
            case 9: return conditional(sub(B), sub(R), sub(R));
            case 10: return apply(sub(Sort::Function()), sub(R));
            case 11: return integral("t", sub(R), sub(R), sub(R));
            case 12: return cardinality(sub(St));
            case 13: return pick(2) ? atan(sub(R)) : asin(sub(R));
            case 14: return pick(2) ? derivative("y", {"x"}) : derivative("u", {"x", "t", "t"});
            default: return neg(pow(sub(R), sub(R)));
        }
    }
    if (sort == B) {
        if (depth == 0) return pick(2) ? var("p", B) : boolean(pick(2));
        switch (pick(10)) {
            case 0: return logical_and(sub(B), sub(B));
            case 1: return logical_or(sub(B), sub(B));
            case 2: return logical_not(sub(B));
            case 3: return lt(sub(R), sub(R));
            case 4: return eq(sub(R), sub(R));
            case 5: return ne(sub(B), sub(B));
            case 6: return eq(sub(St), sub(St));
            case 7: return in(sub(R), sub(St));
            case 8: return forall("x", sub(St), sub(B));
            default: return subset(sub(St), sub(St));
        }
    }
    if (sort == St) {
        if (depth == 0) return pick(2) ? var("A", St) : empty_set();
        switch (pick(6)) {
            case 0: return set_union(sub(St), sub(St));
            case 1: return intersection(sub(St), sub(St));
            case 2: return difference(sub(St), sub(St));
            case 3: return interval(sub(R), sub(R), pick(2), pick(2));
            case 4: return set_builder("x", sub(St), sub(B));
            default: { std::vector<ExprPtr> e; for (unsigned n = pick(3); n > 0; --n) e.push_back(sub(R)); return finite_set(std::move(e)); }
        }
    }
    return depth == 0 || pick(2) ? var("f", Sort::Function()) : lambda("x", sub(R));
}

} // namespace test_support
