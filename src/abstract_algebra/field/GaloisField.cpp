/**
 * @file GaloisField.cpp
 * @brief Finite fields GF(pⁿ) = F_p[x]/(f), Frobenius, and their Galois groups.
 */
#include "cppmath/abstract_algebra/field/GaloisField.hpp"
#include "cppmath/algebra/factor.hpp"
#include "cppmath/number_theory/prime.hpp"
#include <algorithm>
#include <memory>
#include <set>
#include <stdexcept>

namespace cppmath {
namespace abstract_algebra {

using example::FiniteField;
using example::FiniteFieldCoefficients;
using P = example::FiniteFieldPolynomial;

P GaloisFieldAddition::operate(const P& a, const P& b, const GaloisField&) const { return a + b; }
P GaloisFieldAddition::identity(const GaloisField& k) const { return P::zero(k.defining_polynomial().ring()); }
P GaloisFieldMultiplication::operate(const P& a, const P& b, const GaloisField& k) const { return (a * b) % k.defining_polynomial(); }
P GaloisFieldMultiplication::identity(const GaloisField& k) const {
    return P::constant(k.defining_polynomial().ring().one(), k.defining_polynomial().ring());
}

namespace {
unsigned long long power(unsigned long long p, unsigned n) {
    unsigned long long q = 1;
    for (unsigned k = 0; k < n; ++k) {
        q *= p;
        if (q > 1000000) throw std::invalid_argument("GaloisField: more than 10^6 elements");
    }
    return q;
}

// The first monic irreducible of degree n over F_p, trying the lower coefficients as the digits of 0, 1, 2, ... in base p.
P first_irreducible(int p, unsigned n) {
    if (n < 1) throw std::invalid_argument("GaloisField: the degree must be at least 1");
    const FiniteFieldCoefficients ring(std::make_shared<FiniteField>(p));   // throws for p not prime
    const unsigned long long count = power(static_cast<unsigned long long>(p), n);
    for (unsigned long long k = 0; k < count; ++k) {
        std::vector<example::FiniteFieldElement> c;
        unsigned long long rest = k;
        for (unsigned i = 0; i < n; ++i, rest /= static_cast<unsigned long long>(p)) c.push_back(ring.element(rest % static_cast<unsigned long long>(p)));
        c.push_back(ring.one());
        P f(std::move(c), ring);
        if (algebra::is_irreducible(f)) return f;
    }
    throw std::logic_error("GaloisField: no irreducible polynomial found, which can't happen (one exists for every degree)");
}

P checked(P f) {
    if (f.degree() < 1 || !algebra::is_irreducible(f)) throw std::invalid_argument("GaloisField: the defining polynomial must be irreducible over F_p");
    power(static_cast<unsigned long long>(f.ring().characteristic()), static_cast<unsigned>(f.degree()));   // the size limit
    return f;
}
} // namespace

GaloisField::GaloisField(int p, unsigned n) : GaloisField(first_irreducible(p, n)) {}

GaloisField::GaloisField(P f)
    : Field("GF(" + std::to_string(f.ring().characteristic()) + "^" + std::to_string(f.degree()) + ")", 0), ring_(checked(std::move(f))) {
    order_ = ring_.order();
}

int GaloisField::characteristic() const { return defining_polynomial().ring().characteristic(); }

P GaloisField::element(const std::vector<int>& coefficients) const {
    std::vector<example::FiniteFieldElement> c;
    for (int k : coefficients) c.push_back(defining_polynomial().ring().integer(k));
    return ring_.reduce(P(std::move(c), defining_polynomial().ring()));
}

P GaloisField::inverse(const P& a) const {
    if (ring_.reduce(a).is_zero()) throw std::domain_error("GaloisField: 0 has no inverse");
    return ring_.inverse(a);
}

unsigned long long GaloisField::multiplicative_order(const P& a) const {
    if (ring_.reduce(a).is_zero()) throw std::domain_error("GaloisField: 0 has no multiplicative order");
    // The order divides q − 1: start from q − 1 and divide out each prime while the power stays 1.
    unsigned long long order = size() - 1;
    const P one = mul_.identity(*this);
    for (unsigned long long r : number_theory::prime_factorization(size() - 1 > 0 ? size() - 1 : 1)) {
        if (order % r == 0 && pow(a, order / r) == one) order /= r;
    }
    return order;
}

P GaloisField::primitive_element() const {
    for (const auto& a : elements())
        if (!a.is_zero() && multiplicative_order(a) == size() - 1) return a;
    throw std::logic_error("GaloisField: no primitive element, which can't happen (the multiplicative group is cyclic)");
}

std::vector<P> GaloisField::roots_of_defining_polynomial() const {
    std::vector<P> roots{generator()};
    for (std::size_t k = 1; k < degree(); ++k) roots.push_back(frobenius(roots.back()));
    return roots;
}

PermutationGroup GaloisField::galois_group() const {
    const std::vector<P> roots = roots_of_defining_polynomial();
    std::vector<std::size_t> images(roots.size());
    for (std::size_t i = 0; i < roots.size(); ++i) {
        const P image = frobenius(roots[i]);   // Frobenius sends a root of f to a root of f
        images[i] = static_cast<std::size_t>(std::find(roots.begin(), roots.end(), image) - roots.begin());
        if (images[i] == roots.size()) throw std::logic_error("galois_group: Frobenius left the roots, which can't happen");
    }
    return PermutationGroup(roots.size(), {Permutation(images)}, "Gal(" + name() + "/F_" + std::to_string(characteristic()) + ")");
}

std::string GaloisField::toString(const P& a) const {
    const P reduced = ring_.reduce(a);   // named: coefficients() is a reference into it
    const auto& c = reduced.coefficients();
    std::string out;
    for (std::size_t i = c.size(); i-- > 0;) {
        const int v = c[i].residue();
        if (v == 0) continue;
        std::string term = i == 0 ? std::to_string(v) : (v == 1 ? "" : std::to_string(v) + "*") + (i == 1 ? "a" : "a^" + std::to_string(i));
        out += (out.empty() ? "" : " + ") + term;
    }
    return out.empty() ? "0" : out;
}

} // namespace abstract_algebra
} // namespace cppmath
