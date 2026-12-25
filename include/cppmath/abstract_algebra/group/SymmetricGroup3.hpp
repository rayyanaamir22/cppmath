#pragma once
#include "cppmath/abstract_algebra/AlgebraicOperation.hpp"
#include "cppmath/abstract_algebra/group/FiniteGroup.hpp"
#include "cppmath/abstract_algebra/group/GroupElement.hpp"
#include <memory>
#include <vector>

namespace cppmath {
namespace abstract_algebra {

/** @brief Example concrete structures for tests and demos; not part of the abstract hierarchy. */
namespace example {

class SymmetricGroup3;
class SymmetricGroup3Element;
class PermutationComposition;

/**
 * @brief Composition of permutations of {0, 1, 2}: `operate(a, b)` is a(b(x)), i.e. apply b first.
 *
 * Associative, not commutative; the identity is the permutation {0, 1, 2}.
 */
class PermutationComposition : public AlgebraicOperation<SymmetricGroup3Element, SymmetricGroup3> {
public:
    /// The binary operation, named "PermutationComposition".
    PermutationComposition();
    bool has_identity(const SymmetricGroup3& group) const override;
    SymmetricGroup3Element identity(const SymmetricGroup3& group) const override;
    /** @brief a(b(x)): composes the permutations, applying b first. */
    SymmetricGroup3Element operate(const SymmetricGroup3Element& a, const SymmetricGroup3Element& b, const SymmetricGroup3& group) const override;
    bool is_associative(const SymmetricGroup3& group) const override;
    bool is_commutative(const SymmetricGroup3& group) const override;
};

/**
 * @brief Example: the symmetric group S_3 of all 6 permutations of {0, 1, 2} under composition.
 *
 * Non-abelian. Its elements share ownership of the group itself, so create it with
 * `std::make_shared<SymmetricGroup3>()`; `identity()` and `elements()` throw std::logic_error otherwise.
 */
class SymmetricGroup3 : public FiniteGroup<SymmetricGroup3, SymmetricGroup3Element>,
                        public std::enable_shared_from_this<SymmetricGroup3> {
    PermutationComposition op_;
public:
    /// The group S_3, named "S_3" (order 6).
    SymmetricGroup3();
    const AlgebraicOperation<SymmetricGroup3Element, SymmetricGroup3>& operation() const override;
    bool is_abelian() const override;
    /** @brief True if the element's permutation is a rearrangement of {0, 1, 2}. */
    bool contains(const SymmetricGroup3Element& element) const override;
    /** @brief All 6 permutations, in lexicographic order. */
    std::vector<SymmetricGroup3Element> elements() const override;
    /** @brief This group as a shared pointer, for elements to point to. @throws std::logic_error if it isn't held by one. */
    std::shared_ptr<const SymmetricGroup3> self() const;
};

/**
 * @brief Example: a permutation of {0, 1, 2}, stored as images: perm[i] is where i goes.
 *
 * Equality compares the permutation vectors.
 */
class SymmetricGroup3Element : public GroupElement<SymmetricGroup3Element, SymmetricGroup3> {
    std::vector<int> perm_;
public:
    /** @param perm images of 0, 1, 2; not validated here (use SymmetricGroup3::contains). */
    SymmetricGroup3Element(std::shared_ptr<const SymmetricGroup3> parent, const std::vector<int>& perm);
    /// The image vector: permutation()[i] is the image of i.
    const std::vector<int>& permutation() const;
    /** @brief The inverse permutation, so that p * p^{-1} is the identity. */
    SymmetricGroup3Element inverse(const SymmetricGroup3& group) const override;
    /** @brief The identity permutation {0, 1, 2}. */
    SymmetricGroup3Element identity(const SymmetricGroup3& group) const override;
    /** @brief Composition `*this * other`, i.e. apply other first, via the group's operation. */
    SymmetricGroup3Element operate(const SymmetricGroup3Element& other, const SymmetricGroup3& group) const override;
    bool equals(const SymmetricGroup3Element& other) const override;
};

} // namespace example

} // namespace abstract_algebra
} // namespace cppmath
