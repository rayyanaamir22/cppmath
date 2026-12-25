#pragma once
#include "cppmath/abstract_algebra/AlgebraicOperation.hpp"
#include "cppmath/abstract_algebra/AlgebraicStructure.hpp"

namespace cppmath {
namespace abstract_algebra {

/**
 * @brief Abstract vector space V over a field of scalars: vector addition plus scalar multiplication.
 *
 * The examples ℝ² and ℝⁿ are in `vector/R2VectorSpace.hpp` and `vector/NumericVectorSpace.hpp`.
 * @tparam Derived     the concrete space class (CRTP), e.g. R2VectorSpace.
 * @tparam ElementType its vector class, e.g. R2Vector.
 * @tparam ScalarType  the scalar type (currently always double). It isn't used
 *                     by the interface yet: scalar multiplication goes through an
 *                     AlgebraicOperation, which only takes two vectors.
 */
template<typename Derived, typename ElementType, typename ScalarType>
class VectorSpace : public AlgebraicStructure<ElementType> {
public:
    using AlgebraicStructure<ElementType>::AlgebraicStructure;
    virtual ~VectorSpace() = default;
    /** @brief Vector addition u + v. */
    virtual const AlgebraicOperation<ElementType, Derived>& addition_op() const = 0;

    /** @brief The zero vector: the identity of `addition_op()`. */
    ElementType identity() const override {
        return addition_op().identity(static_cast<const Derived&>(*this));
    }
    /**
     * @brief Scalar multiplication. Because AlgebraicOperation is binary on vectors,
     *        the scalar is passed packed into the second vector (see the examples).
     */
    virtual const AlgebraicOperation<ElementType, Derived>& scalar_multiplication_op() const = 0;
};

} // namespace abstract_algebra
} // namespace cppmath 