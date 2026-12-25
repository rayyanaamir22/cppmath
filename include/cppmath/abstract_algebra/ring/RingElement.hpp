#pragma once
#include "cppmath/abstract_algebra/AlgebraicElement.hpp"

namespace cppmath {
namespace abstract_algebra {

/**
 * @brief Abstract element of a ring: supports + and *.
 *
 * It holds no value itself: each concrete element type stores what it is (a residue for Z/4Z). The inherited
 * `operate()` means **addition**.
 * @tparam Derived       the concrete element class (CRTP).
 * @tparam StructureType the ring class it belongs to.
 */
template<typename Derived, typename StructureType>
class RingElement : public AlgebraicElement<Derived, StructureType> {
public:
    using AlgebraicElement<Derived, StructureType>::AlgebraicElement;
    virtual ~RingElement() = default;
    /** @brief `*this + other` in `structure`. */
    virtual Derived add(const Derived& other, const StructureType& structure) const = 0;
    /** @brief `*this * other` in `structure`. */
    virtual Derived multiply(const Derived& other, const StructureType& structure) const = 0;
    /** @brief The primary operation, which for a ring is addition: same as `add()`. */
    Derived operate(const Derived& other, const StructureType& structure) const override {
        return this->add(other, structure);
    }
};

} // namespace abstract_algebra
} // namespace cppmath
