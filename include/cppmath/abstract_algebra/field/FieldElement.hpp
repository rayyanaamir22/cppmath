#pragma once
#include "cppmath/abstract_algebra/AlgebraicElement.hpp"

namespace cppmath {
namespace abstract_algebra {

/**
 * @brief Abstract element of a field: supports +, * and the multiplicative inverse.
 *
 * It holds no value itself: each concrete element type stores what it is (a residue for F_p). The inherited
 * `operate()` means **addition**, through the parent field's `addition_op()`.
 * @tparam Derived       the concrete element class (CRTP).
 * @tparam StructureType the field class it belongs to; must provide `addition_op()`.
 */
template<typename Derived, typename StructureType>
class FieldElement : public AlgebraicElement<Derived, StructureType> {
public:
    using AlgebraicElement<Derived, StructureType>::AlgebraicElement;
    virtual ~FieldElement() = default;
    /** @brief `*this + other` in `structure`. */
    virtual Derived add(const Derived& other, const StructureType& structure) const = 0;
    /** @brief `*this * other` in `structure`. */
    virtual Derived multiply(const Derived& other, const StructureType& structure) const = 0;
    /** @brief Multiplicative inverse; concrete types throw for 0. */
    virtual Derived inverse(const StructureType& structure) const = 0;
    /** @brief The primary operation, which for a field is addition: `structure.addition_op()`. */
    Derived operate(const Derived& other, const StructureType& structure) const override {
        return structure.addition_op().operate(static_cast<const Derived&>(*this), other, structure);
    }
};

} // namespace abstract_algebra
} // namespace cppmath
