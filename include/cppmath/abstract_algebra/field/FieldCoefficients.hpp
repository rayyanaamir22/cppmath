#pragma once
#include "cppmath/abstract_algebra/field/FiniteField.hpp"
#include "cppmath/algebra/polynomial.hpp"
#include <memory>
#include <stdexcept>
#include <utility>

namespace cppmath {
namespace abstract_algebra {
namespace example {

/**
 * @brief F_p as a coefficient ring, so that `algebra::Polynomial` can work over it.
 *
 * The field is known only at run time, so a polynomial has to carry it: an element alone can't say what zero is
 * before there is an element. Two of these are equal when their fields have the same modulus.
 * Shares ownership of the field.
 */
class FiniteFieldCoefficients {
public:
    /** @param field the field. @throws std::invalid_argument if null. */
    explicit FiniteFieldCoefficients(std::shared_ptr<const FiniteField> field) : field_(std::move(field)) {
        if (!field_) throw std::invalid_argument("FiniteFieldCoefficients: the field must not be null");
    }

    /// The field.
    const FiniteField& field() const { return *field_; }
    /// The element 0.
    FiniteFieldElement zero() const { return integer(0); }
    /// The element 1.
    FiniteFieldElement one() const { return integer(1); }
    /// n mod p.
    FiniteFieldElement integer(int n) const { return FiniteFieldElement(field_, n); }
    /// Whether a is 0.
    bool is_zero(const FiniteFieldElement& a) const { return a.residue() == 0; }
    /// Whether a and b are the same element.
    bool equal(const FiniteFieldElement& a, const FiniteFieldElement& b) const { return a.equals(b); }
    /// a + b
    FiniteFieldElement add(const FiniteFieldElement& a, const FiniteFieldElement& b) const { return a.add(b, *field_); }
    /// a - b
    FiniteFieldElement sub(const FiniteFieldElement& a, const FiniteFieldElement& b) const { return add(a, neg(b)); }
    /// a * b
    FiniteFieldElement mul(const FiniteFieldElement& a, const FiniteFieldElement& b) const { return a.multiply(b, *field_); }
    /// -a
    FiniteFieldElement neg(const FiniteFieldElement& a) const { return integer(-a.residue()); }
    /** @brief a / b. @throws std::invalid_argument if b is 0. */
    FiniteFieldElement div(const FiniteFieldElement& a, const FiniteFieldElement& b) const { return mul(a, b.inverse(*field_)); }
    /** @brief Checks that a belongs to this field. @throws std::invalid_argument if it has another modulus. */
    void require(const FiniteFieldElement& a) const {
        if (a.parent_structure()->modulus() != field_->modulus())
            throw std::invalid_argument("FiniteFieldCoefficients: the element belongs to another field");
    }
    /// The characteristic p.
    int characteristic() const { return field_->modulus(); }
    /** @brief The b with b^p = a, which is a itself: a^p = a for every a in F_p (Fermat). */
    FiniteFieldElement pth_root(const FiniteFieldElement& a) const { return a; }
    /// The number of elements, p.
    unsigned long long size() const { return static_cast<unsigned long long>(field_->modulus()); }
    /** @brief The element k, for 0 <= k < p. */
    FiniteFieldElement element(unsigned long long k) const { return integer(static_cast<int>(k % size())); }
    /// Same modulus.
    bool operator==(const FiniteFieldCoefficients& o) const { return field_->modulus() == o.field_->modulus(); }

private:
    std::shared_ptr<const FiniteField> field_;
};

/// Polynomials over a FiniteField: the elements of F_p[x].
using FiniteFieldPolynomial = algebra::Polynomial<FiniteFieldElement, FiniteFieldCoefficients>;

} // namespace example
} // namespace abstract_algebra
} // namespace cppmath
