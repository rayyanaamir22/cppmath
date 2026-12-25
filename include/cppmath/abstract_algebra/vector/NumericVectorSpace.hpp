#pragma once
#include "cppmath/abstract_algebra/vector/VectorElement.hpp"
#include "cppmath/abstract_algebra/vector/VectorSpace.hpp"
#include <memory>
#include <vector>

namespace cppmath {
namespace abstract_algebra {

/** @brief Example concrete structures for tests and demos; not part of the abstract hierarchy. */
namespace example {

class NumericVectorSpace;
class NumericVectorElement;

/**
 * @brief Componentwise addition in R^n; the identity is the zero vector of length n.
 *
 * @throws std::invalid_argument from `operate` if the two vectors differ in length.
 */
class NumericAddition : public AlgebraicOperation<NumericVectorElement, NumericVectorSpace> {
public:
    /// The binary operation, named "NumericAddition".
    NumericAddition();
    bool has_identity(const NumericVectorSpace& vs) const override;
    /** @throws std::logic_error if the space is not held by a shared_ptr. */
    NumericVectorElement identity(const NumericVectorSpace& vs) const override;
    /** @brief Componentwise sum a + b. @throws std::invalid_argument if the lengths differ. */
    NumericVectorElement operate(const NumericVectorElement& a, const NumericVectorElement& b, const NumericVectorSpace& vs) const override;
    bool is_associative(const NumericVectorSpace& vs) const override;
    bool is_commutative(const NumericVectorSpace& vs) const override;
};

/**
 * @brief Scalar multiplication in R^n; the scalar is read from `scalar_as_vector.data()[0]`.
 * @throws std::invalid_argument from `operate` if `scalar_as_vector` is empty.
 */
class NumericScalarMultiplication : public AlgebraicOperation<NumericVectorElement, NumericVectorSpace> {
public:
    /// The binary operation, named "NumericScalarMultiplication".
    NumericScalarMultiplication();
    /** @brief v scaled by the scalar `scalar_as_vector.data()[0]`. @throws std::invalid_argument if that vector is empty. */
    NumericVectorElement operate(const NumericVectorElement& v, const NumericVectorElement& scalar_as_vector, const NumericVectorSpace& vs) const override;
    bool is_associative(const NumericVectorSpace& vs) const override;
    bool is_commutative(const NumericVectorSpace& vs) const override;
};

/**
 * @brief Example: R^n for a fixed dimension n. Infinite, so `order()` is 0.
 *
 * Ownership: its vectors share ownership of the space itself, so create it with `std::make_shared<NumericVectorSpace>(n)`.
 */
class NumericVectorSpace : public VectorSpace<NumericVectorSpace, NumericVectorElement, double>,
                           public std::enable_shared_from_this<NumericVectorSpace> {
    NumericAddition add_op_;
    NumericScalarMultiplication scalar_mul_op_;
    size_t dim_;
public:
    /** @param dim the dimension n. */
    NumericVectorSpace(size_t dim = 3);
    const AlgebraicOperation<NumericVectorElement, NumericVectorSpace>& addition_op() const override;
    const AlgebraicOperation<NumericVectorElement, NumericVectorSpace>& scalar_multiplication_op() const override;
    /** @brief True if the vector has exactly n components. */
    bool contains(const NumericVectorElement& element) const override;
    /** @brief Not all elements (there are infinitely many): the n standard basis vectors e_1..e_n. */
    std::vector<NumericVectorElement> elements() const override;
    /** @brief This space as a shared pointer, for vectors to point to. @throws std::logic_error if it isn't held by one. */
    std::shared_ptr<const NumericVectorSpace> self() const;
    /// The dimension n.
    size_t dim() const { return dim_; }
};

/** @brief Example: a vector in R^n, stored as its components. */
class NumericVectorElement : public VectorElement<NumericVectorElement, NumericVectorSpace> {
    std::vector<double> data_;
public:
    /** @param data the components; the length isn't checked against the space's dimension. */
    NumericVectorElement(std::shared_ptr<const NumericVectorSpace> parent, const std::vector<double>& data);
    /// The components.
    const std::vector<double>& data() const;
    /** @brief `*this + other`, via the space's addition operation. */
    NumericVectorElement add(const NumericVectorElement& other, const NumericVectorSpace& vs) const override;
    /** @brief `scalar * *this`, computed directly. */
    NumericVectorElement scalar_multiply(double scalar, const NumericVectorSpace& vs) const override;
    /** @brief Same length and componentwise equal within 1e-9. */
    bool equals(const NumericVectorElement& other) const override;
};

} // namespace example

} // namespace abstract_algebra
} // namespace cppmath
