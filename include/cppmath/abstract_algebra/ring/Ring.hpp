#pragma once
#include "cppmath/abstract_algebra/AlgebraicOperation.hpp"
#include "cppmath/abstract_algebra/AlgebraicStructure.hpp"

namespace cppmath {
namespace abstract_algebra {

/**
 * @brief Abstract ring (R, +, *): an abelian group under +, associative *, and * distributes over +.
 *
 * The example Z/4Z is in `ring/IntegerMod4.hpp`.
 * @tparam Derived     the concrete ring class (CRTP), e.g. IntegerMod4.
 * @tparam ElementType its element class, e.g. IntegerMod4Element.
 */
template<typename Derived, typename ElementType>
class Ring : public AlgebraicStructure<ElementType> {
public:
    using AlgebraicStructure<ElementType>::AlgebraicStructure;
    virtual ~Ring() = default;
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