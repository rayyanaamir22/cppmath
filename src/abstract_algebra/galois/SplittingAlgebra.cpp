/**
 * @file SplittingAlgebra.cpp
 * @brief The universal splitting algebra ℚ[x₀, …, x_{n−1}]/(Cauchy modules), and resolvents in it.
 */
#include "cppmath/abstract_algebra/galois/SplittingAlgebra.hpp"
#include <set>
#include <sstream>
#include <stdexcept>

namespace cppmath {
namespace abstract_algebra {

using number_theory::BigRational;
using Element = SplittingAlgebra::Element;
using Monomial = SplittingAlgebra::Monomial;

namespace {

void accumulate(Element& into, const Monomial& m, const BigRational& c) {
    if (c.sign() == 0) return;
    auto it = into.find(m);
    if (it == into.end()) {
        into.emplace(m, c);
        return;
    }
    it->second = it->second + c;
    if (it->second.sign() == 0) into.erase(it);
}

// The unreduced product of two polynomials.
Element product(const Element& a, const Element& b, std::size_t n) {
    Element out;
    Monomial m(n);
    for (const auto& [ma, ca] : a)
        for (const auto& [mb, cb] : b) {
            for (std::size_t i = 0; i < n; ++i) m[i] = ma[i] + mb[i];
            accumulate(out, m, ca * cb);
        }
    return out;
}

// Every monomial of total degree `degree` in the variables 0..last, each added to `out` with coefficient c.
void complete_homogeneous(std::size_t last, unsigned degree, std::size_t var, Monomial& m, const BigRational& c, Element& out) {
    if (var == last) {
        m[var] = degree;
        accumulate(out, m, c);
        m[var] = 0;
        return;
    }
    for (unsigned e = 0; e <= degree; ++e) {
        m[var] = e;
        complete_homogeneous(last, degree - e, var + 1, m, c, out);
    }
    m[var] = 0;
}

std::size_t factorial(std::size_t n) { return n <= 1 ? 1 : n * factorial(n - 1); }

} // namespace

SplittingAlgebra::SplittingAlgebra(const algebra::RationalPolynomial& f) : n_(0) {
    if (f.degree() < 1) throw std::invalid_argument("SplittingAlgebra: the polynomial must have degree at least 1");
    if (f.degree() > 7) throw std::invalid_argument("SplittingAlgebra: degrees above 7 are not supported (dimension n! > 5040)");
    f_ = f.monic();
    n_ = static_cast<std::size_t>(f_.degree());
    // g_k = Σ_{j ≥ k} a_j h_{j−k}(x₀..x_k); its leading term in x_k is x_k^(n−k), from j = n, and tails_[k] is the rest,
    // negated, so that x_k^(n−k) = tails_[k] in A.
    for (std::size_t k = 0; k < n_; ++k) {
        Element g;
        Monomial m(n_, 0);
        for (std::size_t j = k; j <= n_; ++j)
            complete_homogeneous(k, static_cast<unsigned>(j - k), 0, m, f_.coefficient(j), g);
        Monomial lead(n_, 0);
        lead[k] = static_cast<unsigned>(n_ - k);
        Element tail;
        for (const auto& [mon, c] : g)
            if (mon != lead) tail.emplace(mon, -c);
        tails_.push_back(std::move(tail));
    }
}

std::size_t SplittingAlgebra::dimension() const { return factorial(n_); }

void SplittingAlgebra::check(const Element& a) const {
    for (const auto& term : a)
        if (term.first.size() != n_) throw std::invalid_argument("SplittingAlgebra: a monomial has the wrong number of variables");
}

Element SplittingAlgebra::root(std::size_t i) const {
    if (i >= n_) throw std::out_of_range("SplittingAlgebra::root: no such root");
    Monomial m(n_, 0);
    m[i] = 1;
    return Element{{m, BigRational(1)}};
}

Element SplittingAlgebra::constant(const BigRational& c) const {
    Element out;
    accumulate(out, Monomial(n_, 0), c);
    return out;
}

Element SplittingAlgebra::add(const Element& a, const Element& b) const {
    Element out = a;
    for (const auto& [m, c] : b) accumulate(out, m, c);
    return out;
}

Element SplittingAlgebra::subtract(const Element& a, const Element& b) const {
    Element out = a;
    for (const auto& [m, c] : b) accumulate(out, m, -c);
    return out;
}

Element SplittingAlgebra::multiply(const Element& a, const Element& b) const {
    check(a);
    check(b);
    return reduce(product(a, b, n_));
}

// Variables are reduced from the last to the first. Rewriting x_k^(n−k) brings in only x₀..x_k, so it never undoes
// the reduction of a later variable; each pass lowers the largest power of x_k left.
Element SplittingAlgebra::reduce(Element a) const {
    check(a);
    for (std::size_t k = n_; k-- > 0;) {
        const unsigned d = static_cast<unsigned>(n_ - k);
        for (;;) {
            // Take every high term out before expanding any: an expansion can land on another high monomial, and
            // must not be erased along with it.
            std::vector<std::pair<Monomial, BigRational>> high;
            for (auto it = a.begin(); it != a.end();) {
                if (it->first[k] >= d) {
                    high.push_back(*it);
                    it = a.erase(it);
                } else {
                    ++it;
                }
            }
            if (high.empty()) break;
            for (const auto& [m, c] : high) {
                Monomial base = m;
                base[k] -= d;
                for (const auto& [tm, tc] : tails_[k]) {
                    Monomial nm = base;
                    for (std::size_t i = 0; i < n_; ++i) nm[i] += tm[i];
                    accumulate(a, nm, c * tc);
                }
            }
        }
    }
    return a;
}

namespace {
Element permuted(const Element& a, const Permutation& sigma, std::size_t n) {
    Element out;
    Monomial nm(n);
    for (const auto& [m, c] : a) {
        for (std::size_t i = 0; i < n; ++i) nm[sigma(i)] = m[i];
        accumulate(out, nm, c);
    }
    return out;
}

// Every permutation of n points, by Heap's algorithm on the image list.
std::vector<Permutation> all_permutations(std::size_t n) {
    std::vector<std::size_t> images(n);
    for (std::size_t i = 0; i < n; ++i) images[i] = i;
    std::vector<Permutation> out;
    std::vector<std::size_t> c(n, 0);
    out.emplace_back(images);
    for (std::size_t i = 0; i < n;) {
        if (c[i] < i) {
            std::swap(images[i % 2 == 0 ? 0 : c[i]], images[i]);
            out.emplace_back(images);
            ++c[i];
            i = 0;
        } else {
            c[i] = 0;
            ++i;
        }
    }
    return out;
}
} // namespace

Element SplittingAlgebra::permute(const Element& a, const Permutation& sigma) const {
    check(a);
    if (sigma.degree() != n_) throw std::invalid_argument("SplittingAlgebra::permute: the permutation acts on the wrong number of points");
    return reduce(permuted(a, sigma, n_));
}

std::optional<BigRational> SplittingAlgebra::as_rational(const Element& a) const {
    const Element r = reduce(a);
    if (r.empty()) return BigRational(0);
    if (r.size() == 1 && r.begin()->first == Monomial(n_, 0)) return r.begin()->second;
    return std::nullopt;
}

std::vector<Element> SplittingAlgebra::orbit(const Element& theta) const {
    check(theta);
    std::set<Element> seen;
    std::vector<Element> out;
    for (const Permutation& sigma : all_permutations(n_)) {
        Element image = permuted(theta, sigma, n_);
        if (seen.insert(image).second) out.push_back(std::move(image));
    }
    return out;
}

algebra::RationalPolynomial SplittingAlgebra::resolvent(const Element& theta) const {
    // coefficients[k] is the coefficient of y^k in ∏ (y − v) over the values taken so far, each an element of A.
    std::vector<Element> coefficients{constant(BigRational(1))};
    for (const Element& image : orbit(theta)) {
        const Element v = reduce(image);
        std::vector<Element> next(coefficients.size() + 1);
        for (std::size_t k = 0; k < coefficients.size(); ++k) {
            next[k + 1] = add(next[k + 1], coefficients[k]);
            next[k] = subtract(next[k], multiply(v, coefficients[k]));
        }
        coefficients = std::move(next);
    }
    std::vector<BigRational> c;
    for (const Element& e : coefficients) {
        const auto value = as_rational(e);
        if (!value) throw std::logic_error("SplittingAlgebra::resolvent: a symmetric coefficient did not reduce to a constant");
        c.push_back(*value);
    }
    return algebra::RationalPolynomial(std::move(c));
}

std::string SplittingAlgebra::toString(const Element& a) const {
    if (a.empty()) return "0";
    std::ostringstream out;
    bool first = true;
    for (auto it = a.rbegin(); it != a.rend(); ++it) {
        const auto& [m, c] = *it;
        const bool negative = c.sign() < 0;
        const BigRational magnitude = negative ? -c : c;
        if (first) out << (negative ? "-" : "");
        else out << (negative ? " - " : " + ");
        first = false;
        bool constant_term = true;
        for (unsigned e : m) constant_term = constant_term && e == 0;
        const bool unit = magnitude == BigRational(1);
        if (!unit || constant_term) out << magnitude.toString();
        bool need_star = !unit || constant_term;
        for (std::size_t i = 0; i < n_; ++i) {
            if (m[i] == 0) continue;
            if (need_star) out << "*";
            out << "x" << i;
            if (m[i] > 1) out << "^" << m[i];
            need_star = true;
        }
    }
    return out.str();
}

} // namespace abstract_algebra
} // namespace cppmath
