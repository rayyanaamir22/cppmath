#pragma once
#include "cppmath/abstract_algebra/AlgebraicOperation.hpp"
#include "cppmath/abstract_algebra/AlgebraicStructure.hpp"

namespace cppmath {
namespace abstract_algebra {

/**
 * @brief Abstract field (F, +, *): a commutative ring where every nonzero element has a multiplicative inverse.
 *
 * The example F_p is in `field/FiniteField.hpp`.
 * @tparam Derived     the concrete field class (CRTP), e.g. FiniteField.
 * @tparam ElementType its element class, e.g. FiniteFieldElement.
 */
template<typename Derived, typename ElementType>
class Field : public AlgebraicStructure<ElementType> {
public:
    using AlgebraicStructure<ElementType>::AlgebraicStructure;
    virtual ~Field() = default;
    /** @brief The additive operation +. */
    virtual const AlgebraicOperation<ElementType, Derived>& addition_op() const = 0;
    /** @brief The multiplicative operation *. */
    virtual const AlgebraicOperation<ElementType, Derived>& multiplication_op() const = 0;

    /** @brief The additive identity 0: the identity of `addition_op()`. */
    ElementType identity() const override {
        return addition_op().identity(static_cast<const Derived&>(*this));
    }

    /** @brief The multiplicative identity 1: the identity of `multiplication_op()`. */
    ElementType one() const {
        return multiplication_op().identity(static_cast<const Derived&>(*this));
    }
};

} // namespace abstract_algebra
} // namespace cppmath
