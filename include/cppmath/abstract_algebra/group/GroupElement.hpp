#pragma once
#include "cppmath/abstract_algebra/AlgebraicElement.hpp"

namespace cppmath {
namespace abstract_algebra {


/**
 * @brief Abstract element of a group: supports the operation, inverse and identity.
 *
 * @tparam Derived       the concrete element class (CRTP).
 * @tparam StructureType the group class it belongs to.
 *
 * It holds no value itself: each concrete element type stores what it is (a permutation for S₃) and defines
 * `equals()` for it.
 */
template<typename Derived, typename StructureType>
class GroupElement : public AlgebraicElement<Derived, StructureType> {
public:
    using AlgebraicElement<Derived, StructureType>::AlgebraicElement;
    virtual ~GroupElement() = default;
    /** @brief The inverse g^{-1}, with g * g^{-1} = identity. */
    virtual Derived inverse(const StructureType& structure) const = 0;
    /** @brief The identity element of `structure`. */
    virtual Derived identity(const StructureType& structure) const = 0;
    /** @brief The group operation `*this * other`. */
    virtual Derived operate(const Derived& other, const StructureType& structure) const override = 0;
};

} // namespace abstract_algebra
} // namespace cppmath 