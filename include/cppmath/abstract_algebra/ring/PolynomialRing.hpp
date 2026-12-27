#pragma once
#include "cppmath/abstract_algebra/ring/Ring.hpp"
#include "cppmath/algebra/irreducible.hpp"
#include "cppmath/algebra/polynomial.hpp"
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

/**
 * @brief Polynomial rings R[x] and their quotients R[x]/(f), as structures over algebra's `Polynomial<T, Ring>`.
 *
 * The elements are plain `Polynomial` values (no parent pointers), as for Q₈ and the permutation groups: a polynomial
 * already carries its coefficient ring. R[x]/(f) is the first step to field extensions (#43): with f irreducible over a
 * field K it is a field, K(α) with α the class of x.
 */
namespace cppmath {
namespace abstract_algebra {

namespace detail {
// Whether a coefficient ring can list its elements: a finite field (size() and element(k)), as F_p can.
template <class CR, class = void>
struct lists_elements : std::false_type {};
template <class CR>
struct lists_elements<CR, std::void_t<decltype(std::declval<const CR&>().size()), decltype(std::declval<const CR&>().element(0ULL))>>
    : std::true_type {};
} // namespace detail

template <class T, class CR> class PolynomialRing;
template <class T, class CR> class PolynomialQuotientRing;

/** @brief Addition of polynomials, in R[x] or in R[x]/(f). Associative and commutative; identity 0. */
template <class T, class CR, class S>
class PolynomialAddition : public AlgebraicOperation<algebra::Polynomial<T, CR>, S> {
public:
    /// The binary operation, named "+".
    PolynomialAddition() : AlgebraicOperation<algebra::Polynomial<T, CR>, S>("+", 2) {}
    /** @brief a + b (reduced mod f in a quotient). */
    algebra::Polynomial<T, CR> operate(const algebra::Polynomial<T, CR>& a, const algebra::Polynomial<T, CR>& b, const S& s) const override {
        return s.reduce(a + b);
    }
    bool is_associative(const S&) const override { return true; }
    bool is_commutative(const S&) const override { return true; }
    bool has_identity(const S&) const override { return true; }
    /** @brief The zero polynomial. */
    algebra::Polynomial<T, CR> identity(const S& s) const override { return algebra::Polynomial<T, CR>::zero(s.coefficient_ring()); }
};

/** @brief Multiplication of polynomials, in R[x] or in R[x]/(f). Associative and commutative; identity 1. */
template <class T, class CR, class S>
class PolynomialMultiplication : public AlgebraicOperation<algebra::Polynomial<T, CR>, S> {
public:
    /// The binary operation, named "*".
    PolynomialMultiplication() : AlgebraicOperation<algebra::Polynomial<T, CR>, S>("*", 2) {}
    /** @brief a b (reduced mod f in a quotient). */
    algebra::Polynomial<T, CR> operate(const algebra::Polynomial<T, CR>& a, const algebra::Polynomial<T, CR>& b, const S& s) const override {
        return s.reduce(a * b);
    }
    bool is_associative(const S&) const override { return true; }
    bool is_commutative(const S&) const override { return true; }
    bool has_identity(const S&) const override { return true; }
    /** @brief The constant 1. */
    algebra::Polynomial<T, CR> identity(const S& s) const override {
        return algebra::Polynomial<T, CR>::constant(s.coefficient_ring().one(), s.coefficient_ring());
    }
};

/**
 * @brief The polynomial ring R[x] over a coefficient ring R (`algebra::NumberRing<T>` for ℚ, `FiniteFieldCoefficients`
 *        for F_p). Infinite, so `order()` is 0.
 * @tparam T  the coefficient type.
 * @tparam CR the coefficient ring, as for `algebra::Polynomial`.
 */
template <class T, class CR = algebra::NumberRing<T>>
class PolynomialRing : public Ring<PolynomialRing<T, CR>, algebra::Polynomial<T, CR>> {
public:
    /// The element type: a polynomial.
    using Element = algebra::Polynomial<T, CR>;
    /** @brief R[x], with the variable named `variable` (for printing). */
    explicit PolynomialRing(CR coefficients = CR(), std::string variable = "x")
        : Ring<PolynomialRing<T, CR>, Element>("R[" + variable + "]", 0), ring_(std::move(coefficients)), variable_(std::move(variable)) {}
    const AlgebraicOperation<Element, PolynomialRing>& addition_op() const override { return add_; }
    const AlgebraicOperation<Element, PolynomialRing>& multiplication_op() const override { return mul_; }
    /** @brief Whether p's coefficients are in this ring's coefficient ring. */
    bool contains(const Element& p) const override { return p.ring() == ring_; }
    /** @brief Not available: R[x] is infinite. @throws std::logic_error always. */
    std::vector<Element> elements() const override { throw std::logic_error("PolynomialRing: R[x] is infinite"); }
    /// The coefficient ring R.
    const CR& coefficient_ring() const { return ring_; }
    /// The variable's name.
    const std::string& variable() const { return variable_; }
    /// The polynomial x.
    Element x() const { return Element::x(ring_); }
    /// a itself: R[x] needs no reduction (the operations share code with the quotient).
    Element reduce(Element a) const { return a; }

private:
    CR ring_;
    std::string variable_;
    PolynomialAddition<T, CR, PolynomialRing> add_;
    PolynomialMultiplication<T, CR, PolynomialRing> mul_;
};

/**
 * @brief The quotient ring K[x]/(f) for a field K and a polynomial f of degree n ≥ 1: polynomials mod f.
 *
 * Each class is represented by its remainder mod f, of degree < n, so it is an n-dimensional vector space over K with
 * basis 1, α, …, αⁿ⁻¹ (α the class of x). An element a is a unit exactly when gcd(a, f) = 1, and then its inverse is
 * Bézout's s in s a + t f = 1 (`algebra::extended_gcd`). So K[x]/(f) is a field exactly when f is irreducible; when f
 * factors, its factors are zero divisors.
 *
 * Invariant: f has degree ≥ 1; every element handed out has degree < deg f.
 */
template <class T, class CR = algebra::NumberRing<T>>
class PolynomialQuotientRing : public Ring<PolynomialQuotientRing<T, CR>, algebra::Polynomial<T, CR>> {
public:
    /// The element type: a remainder mod f.
    using Element = algebra::Polynomial<T, CR>;
    /**
     * @brief K[x]/(f).
     * @throws std::invalid_argument if f has degree < 1.
     */
    explicit PolynomialQuotientRing(Element f, std::string name = "")
        : Ring<PolynomialQuotientRing<T, CR>, Element>(name.empty() ? "K[x]/(f)" : name, 0), f_(std::move(f)) {
        if (f_.degree() < 1) throw std::invalid_argument("PolynomialQuotientRing: the modulus must have degree at least 1");
        if constexpr (detail::lists_elements<CR>::value) {   // finite: q^n elements
            unsigned long long count = 1;
            for (std::ptrdiff_t i = 0; i < f_.degree(); ++i) count *= f_.ring().size();
            this->order_ = static_cast<std::size_t>(count);
        }
    }
    const AlgebraicOperation<Element, PolynomialQuotientRing>& addition_op() const override { return add_; }
    const AlgebraicOperation<Element, PolynomialQuotientRing>& multiplication_op() const override { return mul_; }
    /** @brief Whether a is a reduced remainder (degree < deg f) over the same coefficients. */
    bool contains(const Element& a) const override { return a.ring() == f_.ring() && a.degree() < f_.degree(); }
    /**
     * @brief Every remainder, when K is finite (|K|ⁿ of them); in order of the coefficients from the constant up.
     * @throws std::logic_error if K is infinite; std::invalid_argument if there are more than 10⁶.
     */
    std::vector<Element> elements() const override {
        if constexpr (detail::lists_elements<CR>::value) {
            if (this->order_ > 1000000) throw std::invalid_argument("PolynomialQuotientRing: more than 10^6 elements to list");
            std::vector<Element> out;
            const auto q = f_.ring().size();
            const std::size_t n = static_cast<std::size_t>(f_.degree());
            for (std::size_t k = 0; k < this->order_; ++k) {
                std::vector<T> c;
                std::size_t rest = k;
                for (std::size_t i = 0; i < n; ++i, rest /= static_cast<std::size_t>(q)) c.push_back(f_.ring().element(rest % q));
                out.push_back(Element(std::move(c), f_.ring()));
            }
            return out;
        } else {
            throw std::logic_error("PolynomialQuotientRing: the coefficient field is infinite, so the ring is");
        }
    }
    /// f.
    const Element& modulus() const { return f_; }
    /// n = deg f: the dimension over K.
    std::size_t degree() const { return static_cast<std::size_t>(f_.degree()); }
    /// K.
    const CR& coefficient_ring() const { return f_.ring(); }
    /// α, the class of x.
    Element generator() const { return reduce(Element::x(f_.ring())); }
    /** @brief The remainder of a mod f: its class's representative. */
    Element reduce(const Element& a) const { return a % f_; }
    /** @brief aᵉ, by repeated squaring with a reduction after each product. */
    Element pow(Element a, unsigned long long e) const {
        Element result = Element::constant(f_.ring().one(), f_.ring());
        a = reduce(a);
        for (; e > 0; e >>= 1) {
            if (e & 1) result = reduce(result * a);
            a = reduce(a * a);
        }
        return reduce(result);
    }
    /** @brief Whether a has an inverse: gcd(a, f) = 1. */
    bool is_unit(const Element& a) const { return !reduce(a).is_zero() && algebra::coprime(reduce(a), f_); }
    /**
     * @brief a⁻¹, from Bézout's identity s a + t f = 1.
     * @throws std::domain_error if a is not a unit (0, or a zero divisor sharing a factor with f).
     */
    Element inverse(const Element& a) const {
        const auto b = algebra::extended_gcd(reduce(a), f_);
        if (b.g.degree() != 0) throw std::domain_error("PolynomialQuotientRing: the element is not invertible (it shares a factor with the modulus)");
        return reduce(b.s);
    }

private:
    Element f_;
    PolynomialAddition<T, CR, PolynomialQuotientRing> add_;
    PolynomialMultiplication<T, CR, PolynomialQuotientRing> mul_;
};

} // namespace abstract_algebra
} // namespace cppmath
