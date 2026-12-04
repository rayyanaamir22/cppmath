#pragma once
#include "cppmath/abstract_algebra/AlgebraicOperation.hpp"
#include "cppmath/abstract_algebra/AlgebraicStructure.hpp"

namespace cppmath {
namespace abstract_algebra {

/**
 * @brief Abstract group (G, *): one associative operation with an identity and inverses.
 *
 * What every group provides, whatever its elements are. Two refinements say how elements are handled:
 *  - `FiniteGroup`: discrete groups whose elements are `GroupElement` objects that know their group (S₃, Q₈, ...),
 *    with algorithms that list every element;
 *  - `LieGroup`: continuous groups whose elements are plain values (rotation matrices, unit quaternions), with an
 *    exponential map from their Lie algebra.
 * Generic algorithms (`power`, `commutator`, `check_group_axioms`, ...) work on this interface, so they apply to both.
 *
 * @tparam Derived     the concrete group class (CRTP), e.g. SymmetricGroup3.
 * @tparam ElementType its element type.
 */
template<typename Derived, typename ElementType>
class Group : public AlgebraicStructure<ElementType> {
public:
    using AlgebraicStructure<ElementType>::AlgebraicStructure;
    /// The element type.
    using element_type = ElementType;
    virtual ~Group() = default;
    /** @brief The group operation *. */
    virtual const AlgebraicOperation<ElementType, Derived>& operation() const = 0;

    /** @brief The identity element: the identity of `operation()`. */
    ElementType identity() const override {
        return operation().identity(static_cast<const Derived&>(*this));
    }
    /** @brief The inverse a⁻¹, with a a⁻¹ = a⁻¹ a = identity. */
    virtual ElementType inverse(const ElementType& a) const = 0;
    /** @brief Whether a and b are the same element (exactly, or to a tolerance for continuous groups). */
    virtual bool equal(const ElementType& a, const ElementType& b) const = 0;
    /** @brief Whether the group is abelian (its operation is commutative). */
    virtual bool is_abelian() const = 0;

    /** @brief The product a * b, through `operation()`. */
    ElementType compose(const ElementType& a, const ElementType& b) const {
        return operation().operate(a, b, static_cast<const Derived&>(*this));
    }
};

} // namespace abstract_algebra
} // namespace cppmath
