// Galois groups of polynomials over ℚ: which permutations of the roots respect every algebraic relation among them.
#include "cppmath/abstract_algebra/galois/GaloisGroup.hpp"
#include "cppmath/algebra/expression.hpp"
#include "cppmath/core/Printer.hpp"
#include <iostream>

using namespace cppmath;
using namespace cppmath::abstract_algebra;
using algebra::RationalPolynomial;
using number_theory::BigRational;

namespace {
RationalPolynomial poly(std::initializer_list<long long> c) {
    std::vector<BigRational> v;
    for (long long k : c) v.emplace_back(k);
    return RationalPolynomial(std::move(v));
}

std::string show(const RationalPolynomial& f) { return core::pretty(*algebra::to_expression(f, "x")); }

void report(const RationalPolynomial& f) {
    const GaloisGroup g = galois_group(f);
    std::cout << show(f) << "\n  G = " << g.name;
    if (g.order.sign() > 0) std::cout << ", of order " << g.order.toString();
    if (g.solvable) std::cout << (*g.solvable ? ", solvable by radicals" : ", NOT solvable by radicals");
    if (!g.proven) std::cout << " (not proven)";
    std::cout << "\n";
    for (const std::string& r : g.reasons) std::cout << "    " << r << "\n";
}
} // namespace

int main() {
    std::cout << "=== Degrees 3 and 4: discriminant and resolvent cubic ===\n";
    report(poly({1, -3, 0, 1}));      // x³ − 3x + 1, roots 2cos(2πk/9)
    report(poly({-2, 0, 0, 1}));      // ∛2
    report(poly({1, 0, -10, 0, 1}));  // √2 + √3
    report(poly({1, 1, 1, 1, 1}));    // the 5th roots of unity
    report(poly({-2, 0, 0, 0, 1}));   // ∜2
    report(poly({12, 8, 0, 0, 1}));

    std::cout << "\n=== Degree 5: the sextic resolvent, computed exactly in the splitting algebra ===\n";
    report(poly({-2, 0, 0, 0, 0, 1}));     // ⁵√2: solvable
    report(poly({16, 20, 0, 0, 0, 1}));
    report(poly({-1, -1, 0, 0, 0, 1}));    // the classic quintic with no formula

    std::cout << "\n=== Chebotarev: how x^5 - x - 1 factors mod p, over 1000 primes ===\n";
    std::cout << "  (S5 has 1 identity, 10 transpositions, 20 3-cycles, 30 4-cycles, 24 5-cycles, 15 of type 2+2, 20 of type 3+2)\n";
    for (const auto& [type, count] : frobenius_cycle_types(poly({-1, -1, 0, 0, 0, 1}), 1000)) {
        std::string t;
        for (std::size_t d : type) t += (t.empty() ? "" : "+") + std::to_string(d);
        std::cout << "  degrees " << t << ": " << count << " primes (" << count * 120 / 1000.0 << "/120)\n";
    }

    std::cout << "\n=== Higher degree: Jordan's theorems, or an estimate ===\n";
    report(poly({-1, -1, 0, 0, 0, 0, 0, 1}));   // x⁷ − x − 1
    report(poly({3, -7, 0, 0, 0, 0, 0, 1}));    // Trinks' polynomial: PSL(2, 7), order 168
}
