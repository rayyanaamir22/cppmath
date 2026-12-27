#pragma once
#include "cppmath/abstract_algebra/field/Field.hpp"
#include "cppmath/abstract_algebra/ring/PolynomialRing.hpp"
#include "cppmath/algebra/factor_rational.hpp"
#include "cppmath/linalg/matrix.hpp"
#include <complex>
#include <string>
#include <vector>

namespace cppmath {
namespace abstract_algebra {

class NumberField;

/** @brief Addition in a number field: of remainders, which needs no reduction. */
class NumberFieldAddition : public AlgebraicOperation<algebra::RationalPolynomial, NumberField> {
public:
    /// The binary operation, named "+".
    NumberFieldAddition() : AlgebraicOperation("+", 2) {}
    algebra::RationalPolynomial operate(const algebra::RationalPolynomial& a, const algebra::RationalPolynomial& b, const NumberField& k) const override;
    bool is_associative(const NumberField&) const override { return true; }
    bool is_commutative(const NumberField&) const override { return true; }
    bool has_identity(const NumberField&) const override { return true; }
    algebra::RationalPolynomial identity(const NumberField&) const override { return algebra::RationalPolynomial(); }
};

/** @brief Multiplication in a number field: the product, reduced mod the defining polynomial. */
class NumberFieldMultiplication : public AlgebraicOperation<algebra::RationalPolynomial, NumberField> {
public:
    /// The binary operation, named "*".
    NumberFieldMultiplication() : AlgebraicOperation("*", 2) {}
    algebra::RationalPolynomial operate(const algebra::RationalPolynomial& a, const algebra::RationalPolynomial& b, const NumberField& k) const override;
    bool is_associative(const NumberField&) const override { return true; }
    bool is_commutative(const NumberField&) const override { return true; }
    bool has_identity(const NumberField&) const override { return true; }
    /** @brief The constant 1. */
    algebra::RationalPolynomial identity(const NumberField&) const override;
};

/**
 * @brief A number field ℚ(α) = ℚ[x]/(m), for an irreducible polynomial m over ℚ: α is a root of m.
 *
 * Elements are remainders mod m, a₀ + a₁α + ⋯ + aₙ₋₁αⁿ⁻¹ with rational coefficients (exact, `BigRational`), so
 * [ℚ(α) : ℚ] = n = deg m, with basis 1, α, …, αⁿ⁻¹. Every nonzero element has an inverse from Bézout's identity,
 * because m is irreducible: gcd(a, m) = 1.
 * - `minimal_polynomial(β)`: the first linear dependency among 1, β, β², … (exact row reduction, `linalg::fundamental_subspaces`).
 * - `trace(β)` and `norm(β)`: the trace and determinant of multiplication by β, a linear map of ℚ(α) as a ℚ-vector space.
 * - `embeddings()`: the n complex roots of m, one for each way to embed ℚ(α) in ℂ.
 *
 * Invariant: m is irreducible over ℚ, of degree ≥ 1.
 */
class NumberField : public Field<NumberField, algebra::RationalPolynomial> {
public:
    /// The element type: a remainder mod m.
    using Element = algebra::RationalPolynomial;
    /**
     * @brief ℚ(α) for α a root of m.
     * @param generator the name of α, for printing.
     * @throws std::invalid_argument if m is not irreducible over ℚ (or is constant).
     */
    explicit NumberField(Element m, std::string generator = "a");
    /** @brief ℚ(√d) = ℚ[x]/(x² − d), with the generator printed as `a`. @throws std::invalid_argument if d is a square (then x² − d factors). */
    static NumberField quadratic(long long d);
    /**
     * @brief ℚ(ζₙ) = ℚ[x]/(Φₙ), the n-th cyclotomic field, with ζₙ printed as `z`. Φₙ is the product of x − ζ over the
     *        primitive n-th roots of unity, of degree φ(n). @throws std::invalid_argument if n < 1.
     */
    static NumberField cyclotomic(unsigned n);

    const AlgebraicOperation<Element, NumberField>& addition_op() const override { return add_; }
    const AlgebraicOperation<Element, NumberField>& multiplication_op() const override { return mul_; }
    /** @brief Whether a is a reduced remainder (degree < n). */
    bool contains(const Element& a) const override { return a.degree() < static_cast<std::ptrdiff_t>(degree()); }
    /** @brief Not available: a number field is infinite. @throws std::logic_error always. */
    std::vector<Element> elements() const override { throw std::logic_error("NumberField: the field is infinite"); }

    /// n = [ℚ(α) : ℚ] = deg m.
    std::size_t degree() const { return ring_.degree(); }
    /// m, the defining polynomial (as given).
    const Element& defining_polynomial() const { return ring_.modulus(); }
    /// α.
    Element generator() const { return ring_.generator(); }
    /// The name of α.
    const std::string& generator_name() const { return name_; }
    /** @brief The class of p: its remainder mod m. */
    Element element(const Element& p) const { return ring_.reduce(p); }
    /** @brief The rational number q, as an element. */
    Element rational(const number_theory::BigRational& q) const;
    /** @brief a⁻¹. @throws std::domain_error if a is 0. */
    Element inverse(const Element& a) const;
    /** @brief aᵉ; a negative e uses the inverse. @throws std::domain_error if a is 0 and e < 0. */
    Element pow(const Element& a, long long e) const;

    /** @brief The n x n matrix of multiplication by a in the basis 1, α, …, αⁿ⁻¹: column j is a αʲ. */
    linalg::Matrix<number_theory::BigRational> multiplication_matrix(const Element& a) const;
    /** @brief Tr(a): the trace of multiplication by a, the sum of a's images under the n embeddings. */
    number_theory::BigRational trace(const Element& a) const;
    /** @brief N(a): the determinant of multiplication by a, the product of a's images; nonzero exactly when a ≠ 0. */
    number_theory::BigRational norm(const Element& a) const;
    /**
     * @brief The minimal polynomial of a over ℚ: the monic polynomial of least degree with a as a root. Its degree
     *        divides n, and it is irreducible.
     */
    Element minimal_polynomial(const Element& a) const;

    /** @brief The n complex roots of m: the images of α under the embeddings ℚ(α) → ℂ. */
    std::vector<std::complex<double>> embeddings() const;
    /** @brief a's value when α is the complex number `root`. */
    std::complex<double> evaluate(const Element& a, std::complex<double> root) const;

    /** @brief a in terms of α: `1 / 2 * a ^ 2 - 3`. */
    std::string toString(const Element& a) const;
    /** @brief The same in LaTeX, through `core::latex`. */
    std::string toLatex(const Element& a) const;

private:
    PolynomialQuotientRing<number_theory::BigRational> ring_;
    std::string name_;
    NumberFieldAddition add_;
    NumberFieldMultiplication mul_;
};

} // namespace abstract_algebra
} // namespace cppmath
