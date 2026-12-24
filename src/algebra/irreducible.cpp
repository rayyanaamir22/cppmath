/**
 * @file irreducible.cpp
 * @brief Irreducibility over ℤ, ℚ, ℝ and ℂ, and factoring over ℝ.
 */
#include "cppmath/algebra/irreducible.hpp"
#include "cppmath/algebra/roots.hpp"
#include "cppmath/number_theory/big_integer.hpp"
#include <algorithm>

namespace cppmath {
namespace algebra {

namespace {
using number_theory::BigInteger;
using number_theory::BigRational;

// Whether |n| is prime, by trial division (constants in coursework are small; 10^12 takes a moment).
bool prime_integer(BigInteger n) {
    n = n.abs();
    if (n < BigInteger(2)) return false;
    for (long long d = 2; BigInteger(d) * BigInteger(d) <= n; ++d)
        if ((n % BigInteger(d)).is_zero()) return false;
    return true;
}
} // namespace

bool is_irreducible(const RationalPolynomial& p, Over ring) {
    if (p.is_zero()) throw std::invalid_argument("is_irreducible: the zero polynomial is not irreducible or reducible");
    const std::ptrdiff_t n = p.degree();
    const auto& c = p.coefficients();
    switch (ring) {
        case Over::Complex: return n == 1;
        case Over::Reals:
            if (n == 1) return true;
            if (n == 2) return (c[1] * c[1] - BigRational(4) * c[2] * c[0]).sign() < 0;
            return false;
        case Over::Rationals: return n >= 1 && is_irreducible_rational(p);
        case Over::Integers: {
            BigInteger content(0);
            for (const auto& k : c) {
                if (!k.is_integer()) throw std::invalid_argument("is_irreducible: over the integers the coefficients must be integers");
                content = gcd(content, k.numerator());
            }
            if (n == 0) return prime_integer(c[0].numerator());   // a constant: irreducible when it is ± a prime
            return content == BigInteger(1) && is_irreducible_rational(p);   // Gauss's lemma
        }
    }
    return false;
}

bool is_prime(const RationalPolynomial& p, Over ring) { return is_irreducible(p, ring); }

RealFactorization factor_over_reals(const Polynomial<double>& p, double tolerance) {
    if (p.is_zero()) throw std::invalid_argument("factor_over_reals: the zero polynomial has no factorisation");
    RealFactorization out;
    out.leading = p.coefficients().back();
    if (p.degree() < 1) return out;
    std::vector<std::pair<Polynomial<double>, unsigned>> quadratics;
    for (const ComplexRoot& r : complex_roots(p, tolerance)) {
        if (r.value.imag() == 0) out.factors.push_back({Polynomial<double>({-r.value.real(), 1}), r.multiplicity});
        else if (r.value.imag() > 0)   // one quadratic per conjugate pair: (x - z)(x - z̄) = x² - 2 Re z x + |z|²
            quadratics.push_back({Polynomial<double>({std::norm(r.value), -2 * r.value.real(), 1}), r.multiplicity});
    }
    out.factors.insert(out.factors.end(), quadratics.begin(), quadratics.end());
    return out;
}

} // namespace algebra
} // namespace cppmath
