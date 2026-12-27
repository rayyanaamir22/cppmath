/**
 * @file NumberField.cpp
 * @brief Number fields ℚ(α) = ℚ[x]/(m): exact arithmetic, minimal polynomials, trace and norm.
 */
#include "cppmath/abstract_algebra/field/NumberField.hpp"
#include "cppmath/algebra/expression.hpp"
#include "cppmath/algebra/roots.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/linalg/subspaces.hpp"
#include <stdexcept>

namespace cppmath {
namespace abstract_algebra {

using number_theory::BigInteger;
using number_theory::BigRational;
using Q = algebra::RationalPolynomial;

Q NumberFieldAddition::operate(const Q& a, const Q& b, const NumberField&) const { return a + b; }
Q NumberFieldMultiplication::operate(const Q& a, const Q& b, const NumberField& k) const { return k.element(a * b); }
Q NumberFieldMultiplication::identity(const NumberField&) const { return Q::constant(BigRational(1)); }

namespace {
Q checked(Q m) {
    if (m.degree() < 1 || !algebra::is_irreducible_rational(m))
        throw std::invalid_argument("NumberField: the defining polynomial must be irreducible over Q");
    return m;
}
} // namespace

NumberField::NumberField(Q m, std::string generator)
    : Field("Q(" + generator + ")", 0), ring_(checked(std::move(m))), name_(std::move(generator)) {}

NumberField NumberField::quadratic(long long d) {
    return NumberField(Q({BigRational(-d), BigRational(0), BigRational(1)}), "a");   // a = √d
}

NumberField NumberField::cyclotomic(unsigned n) {
    if (n < 1) throw std::invalid_argument("NumberField::cyclotomic: n must be at least 1");
    // xⁿ − 1 = ∏_{d | n} Φ_d, so Φₙ = (xⁿ − 1) / ∏_{d | n, d < n} Φ_d.
    std::vector<Q> phi(n + 1);
    for (unsigned k = 1; k <= n; ++k) {
        if (n % k != 0) continue;
        Q p = Q::monomial(BigRational(1), k) - Q::constant(BigRational(1));
        for (unsigned d = 1; d < k; ++d)
            if (k % d == 0) p = p / phi[d];
        phi[k] = p;
    }
    return NumberField(phi[n], "z");   // z = ζₙ = e^{2πi/n}
}

Q NumberField::rational(const BigRational& q) const { return Q::constant(q); }

Q NumberField::inverse(const Q& a) const {
    if (element(a).is_zero()) throw std::domain_error("NumberField: 0 has no inverse");
    return ring_.inverse(a);
}

Q NumberField::pow(const Q& a, long long e) const {
    if (e < 0) return ring_.pow(inverse(a), static_cast<unsigned long long>(-e));
    return ring_.pow(a, static_cast<unsigned long long>(e));
}

linalg::Matrix<BigRational> NumberField::multiplication_matrix(const Q& a) const {
    const std::size_t n = degree();
    linalg::Matrix<BigRational> m(n, n);
    Q column = element(a);   // a αʲ for j = 0, 1, ...
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < n; ++i) m(i, j) = column.coefficient(i);
        column = element(column * generator());
    }
    return m;
}

BigRational NumberField::trace(const Q& a) const {
    const auto m = multiplication_matrix(a);
    BigRational t(0);
    for (std::size_t i = 0; i < degree(); ++i) t = t + m(i, i);
    return t;
}

BigRational NumberField::norm(const Q& a) const {
    // The determinant by exact Gaussian elimination: the product of the pivots, with a sign per row swap.
    auto m = multiplication_matrix(a);
    const std::size_t n = degree();
    BigRational det(1);
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        while (p < n && m(p, c).sign() == 0) ++p;
        if (p == n) return BigRational(0);
        if (p != c) {
            for (std::size_t j = 0; j < n; ++j) std::swap(m(p, j), m(c, j));
            det = -det;
        }
        det = det * m(c, c);
        for (std::size_t i = c + 1; i < n; ++i) {
            const BigRational f = m(i, c) / m(c, c);
            for (std::size_t j = c; j < n; ++j) m(i, j) = m(i, j) - f * m(c, j);
        }
    }
    return det;
}

Q NumberField::minimal_polynomial(const Q& a) const {
    const std::size_t n = degree();
    // Columns 1, a, a², …: the first k for which they are dependent gives the relation c₀ + c₁a + ⋯ + cₖaᵏ = 0.
    std::vector<Q> powers{Q::constant(BigRational(1))};
    for (std::size_t k = 1; k <= n; ++k) {
        powers.push_back(element(powers.back() * element(a)));
        linalg::Matrix<BigRational> m(n, k + 1);
        for (std::size_t j = 0; j <= k; ++j)
            for (std::size_t i = 0; i < n; ++i) m(i, j) = powers[j].coefficient(i);
        const auto s = linalg::fundamental_subspaces(m);
        if (s.null_space.empty()) continue;
        std::vector<BigRational> c = s.null_space.front();   // one relation: the powers below k are independent
        const BigRational lead = c[k];
        for (auto& x : c) x = x / lead;
        return Q(c);
    }
    throw std::logic_error("minimal_polynomial: no relation up to the degree, which can't happen");
}

std::vector<std::complex<double>> NumberField::embeddings() const {
    std::vector<double> c;
    for (const auto& k : defining_polynomial().coefficients()) c.push_back(k.to_double());
    std::vector<std::complex<double>> out;
    for (const auto& r : algebra::complex_roots(algebra::Polynomial<double>(c)))
        for (unsigned k = 0; k < r.multiplicity; ++k) out.push_back(r.value);
    return out;
}

std::complex<double> NumberField::evaluate(const Q& a, std::complex<double> root) const {
    std::complex<double> v = 0;
    const Q reduced = element(a);   // named: coefficients() is a reference into it
    const auto& c = reduced.coefficients();
    for (std::size_t i = c.size(); i-- > 0;) v = v * root + c[i].to_double();
    return v;
}

std::string NumberField::toString(const Q& a) const { return core::pretty(*algebra::to_expression(element(a), name_)); }
std::string NumberField::toLatex(const Q& a) const { return core::latex(*algebra::to_expression(element(a), name_)); }

} // namespace abstract_algebra
} // namespace cppmath
