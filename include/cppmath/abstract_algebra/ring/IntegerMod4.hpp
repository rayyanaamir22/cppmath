#pragma once
#include "cppmath/abstract_algebra/ring/Ring.hpp"
#include "cppmath/abstract_algebra/ring/RingElement.hpp"
#include <memory>
#include <vector>

namespace cppmath {
namespace abstract_algebra {

/** @brief Example concrete structures for tests and demos; not part of the abstract hierarchy. */
namespace example {

class IntegerMod4;
class IntegerMod4Element;
class Mod4Addition;
class Mod4Multiplication;

/** @brief Addition mod 4. Associative and commutative; identity 0. */
class Mod4Addition : public AlgebraicOperation<IntegerMod4Element, IntegerMod4> {
public:
    /// The binary operation, named "Mod4Addition".
    Mod4Addition();
    bool has_identity(const IntegerMod4& ring) const override;
    /** @throws std::logic_error if the ring is not held by a shared_ptr. */
    IntegerMod4Element identity(const IntegerMod4& ring) const override;
    /** @brief (a + b) mod 4; the result's parent is a's parent. */
    IntegerMod4Element operate(const IntegerMod4Element& a, const IntegerMod4Element& b, const IntegerMod4& ring) const override;
    bool is_associative(const IntegerMod4& ring) const override;
    bool is_commutative(const IntegerMod4& ring) const override;
};

/** @brief Multiplication mod 4. Associative and commutative; identity 1. */
class Mod4Multiplication : public AlgebraicOperation<IntegerMod4Element, IntegerMod4> {
public:
    /// The binary operation, named "Mod4Multiplication".
    Mod4Multiplication();
    bool has_identity(const IntegerMod4& ring) const override;
    /** @throws std::logic_error if the ring is not held by a shared_ptr. */
    IntegerMod4Element identity(const IntegerMod4& ring) const override;
    /** @brief (a * b) mod 4; the result's parent is a's parent. */
    IntegerMod4Element operate(const IntegerMod4Element& a, const IntegerMod4Element& b, const IntegerMod4& ring) const override;
    bool is_associative(const IntegerMod4& ring) const override;
    bool is_commutative(const IntegerMod4& ring) const override;
};

/**
 * @brief Example: the ring Z/4Z = {0, 1, 2, 3} with + and * mod 4.
 *
 * Not a field: 2 has no multiplicative inverse.
 *
 * Ownership: its elements share ownership of the ring itself, so create it with `std::make_shared<IntegerMod4>()`.
 */
class IntegerMod4 : public Ring<IntegerMod4, IntegerMod4Element>, public std::enable_shared_from_this<IntegerMod4> {
    Mod4Addition add_op_;
    Mod4Multiplication mul_op_;
public:
    /// The ring Z/4Z, named "Z/4Z" (order 4).
    IntegerMod4();
    const AlgebraicOperation<IntegerMod4Element, IntegerMod4>& addition_op() const override;
    const AlgebraicOperation<IntegerMod4Element, IntegerMod4>& multiplication_op() const override;
    /** @brief True if the element's residue is in 0..3. */
    bool contains(const IntegerMod4Element& element) const override;
    /** @brief 0, 1, 2, 3. @throws std::logic_error if the ring is not held by a shared_ptr. */
    std::vector<IntegerMod4Element> elements() const override;
    /** @brief This ring as a shared pointer, for elements to point to. @throws std::logic_error if it isn't held by one. */
    std::shared_ptr<const IntegerMod4> self() const;
};

/** @brief Example: an element of Z/4Z, stored as its residue in 0..3. */
class IntegerMod4Element : public RingElement<IntegerMod4Element, IntegerMod4> {
    int residue_;
public:
    /**
     * @param value any integer; reduced into 0..3, so -1 becomes 3.
     */
    IntegerMod4Element(std::shared_ptr<const IntegerMod4> parent, int value);
    /// The representative in 0..3.
    int residue() const { return residue_; }
    /** @brief Same residue. */
    bool equals(const IntegerMod4Element& other) const override { return residue_ == other.residue_; }
    /** @brief Sum mod 4, via the ring's addition operation. */
    IntegerMod4Element add(const IntegerMod4Element& other, const IntegerMod4& ring) const override;
    /** @brief Product mod 4, via the ring's multiplication operation. */
    IntegerMod4Element multiply(const IntegerMod4Element& other, const IntegerMod4& ring) const override;
};

} // namespace example

} // namespace abstract_algebra
} // namespace cppmath
