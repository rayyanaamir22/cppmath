#pragma once
#include "cppmath/abstract_algebra/field/Field.hpp"
#include "cppmath/abstract_algebra/field/FieldElement.hpp"
#include <memory>
#include <vector>

namespace cppmath {
namespace abstract_algebra {

/** @brief Example concrete structures for tests and demos; not part of the abstract hierarchy. */
namespace example {

class FiniteField;
class FiniteFieldElement;

/** @brief Addition mod p in a FiniteField. Associative and commutative; identity 0. */
class Addition : public AlgebraicOperation<FiniteFieldElement, FiniteField> {
public:
    /// The binary operation, named "Addition".
    Addition();
    bool has_identity(const FiniteField& field) const override;
    /** @throws std::logic_error if the field is not held by a shared_ptr (see FiniteField). */
    FiniteFieldElement identity(const FiniteField& field) const override;
    /** @brief (a + b) mod p, with p taken from `field`; the result's parent is a's parent. */
    FiniteFieldElement operate(const FiniteFieldElement& a, const FiniteFieldElement& b, const FiniteField& field) const override;
    bool is_associative(const FiniteField& field) const override;
    bool is_commutative(const FiniteField& field) const override;
};

/** @brief Multiplication mod p in a FiniteField. Associative and commutative; identity 1. */
class Multiplication : public AlgebraicOperation<FiniteFieldElement, FiniteField> {
public:
    /// The binary operation, named "Multiplication".
    Multiplication();
    bool has_identity(const FiniteField& field) const override;
    /** @throws std::logic_error if the field is not held by a shared_ptr (see FiniteField). */
    FiniteFieldElement identity(const FiniteField& field) const override;
    /** @brief (a * b) mod p, with p taken from `field`; the result's parent is a's parent. */
    FiniteFieldElement operate(const FiniteFieldElement& a, const FiniteFieldElement& b, const FiniteField& field) const override;
    bool is_associative(const FiniteField& field) const override;
    bool is_commutative(const FiniteField& field) const override;
};

/**
 * @brief Example: integers mod p, written Z/pZ or F_p.
 *
 * This is a field exactly when p is prime, so the constructor rejects every other p. (For a composite modulus use a
 * ring, e.g. IntegerMod4.)
 *
 * Ownership: the elements it hands out share ownership of the field itself, so it must be created with
 * `std::make_shared<FiniteField>(p)`. Then an element can never outlive its field. A field on the stack can still
 * be used for its modulus and operations, but asking it for elements throws.
 */
class FiniteField : public Field<FiniteField, FiniteFieldElement>, public std::enable_shared_from_this<FiniteField> {
    int p_;
    Addition add_op_;
    Multiplication mul_op_;
public:
    /**
     * @param p the modulus.
     * @throws std::invalid_argument if p is not prime (this includes p < 2).
     */
    FiniteField(int p);
    /// The modulus p.
    int modulus() const;
    const AlgebraicOperation<FiniteFieldElement, FiniteField>& addition_op() const override;
    const AlgebraicOperation<FiniteFieldElement, FiniteField>& multiplication_op() const override;
    /** @brief True if the element's residue is in 0..p-1. */
    bool contains(const FiniteFieldElement& element) const override;
    /** @brief 0, 1, ..., p-1. @throws std::logic_error if the field is not held by a shared_ptr. */
    std::vector<FiniteFieldElement> elements() const override;
    /** @brief The residue of `value` mod p, as an element. @throws std::logic_error if the field is not held by a shared_ptr. */
    FiniteFieldElement element(int value) const;
    /** @brief This field as a shared pointer, for elements to point to. @throws std::logic_error if it isn't held by one. */
    std::shared_ptr<const FiniteField> self() const;
};

/**
 * @brief Example: an element of Z/pZ, stored as its residue in 0..p-1.
 *
 * Invariant: the parent is not null, and 0 <= residue() < p.
 */
class FiniteFieldElement : public FieldElement<FiniteFieldElement, FiniteField> {
    int residue_;
public:
    /**
     * @param parent the field the element lives in.
     * @param value  any integer; reduced into 0..p-1, so -1 becomes p-1.
     * @throws std::invalid_argument if `parent` is null.
     */
    FiniteFieldElement(std::shared_ptr<const FiniteField> parent, int value);
    /// The representative in 0..p-1.
    int residue() const { return residue_; }
    /** @brief Same residue (in the same field). */
    bool equals(const FiniteFieldElement& other) const override { return residue_ == other.residue_; }
    /** @brief Sum mod p, via the field's addition operation. */
    FiniteFieldElement add(const FiniteFieldElement& other, const FiniteField& field) const override;
    /** @brief Product mod p, via the field's multiplication operation. */
    FiniteFieldElement multiply(const FiniteFieldElement& other, const FiniteField& field) const override;
    /**
     * @brief Multiplicative inverse mod p, found with the extended Euclidean algorithm.
     * @throws std::invalid_argument if the element is 0, which has no inverse.
     */
    FiniteFieldElement inverse(const FiniteField& field) const override;
};

} // namespace example

} // namespace abstract_algebra
} // namespace cppmath
