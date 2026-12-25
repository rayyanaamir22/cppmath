#pragma once
#include "cppmath/abstract_algebra/AlgebraicElement.hpp"
#include "cppmath/abstract_algebra/vector/VectorSpace.hpp"
#include <memory>
#include <vector>

namespace cppmath {
namespace abstract_algebra {

/** @brief Example concrete structures for tests and demos; not part of the abstract hierarchy. */
namespace example {

class R2VectorSpace;
class R2Vector;

/** @brief Componentwise addition in R^2. Associative and commutative; identity (0, 0). */
class R2Addition : public AlgebraicOperation<R2Vector, R2VectorSpace> {
public:
    /// The binary operation, named "R2Addition".
    R2Addition();
    bool has_identity(const R2VectorSpace& vs) const override;
    /** @throws std::logic_error if the space is not held by a shared_ptr. */
    R2Vector identity(const R2VectorSpace& vs) const override;
    /** @brief Componentwise sum a + b; the result's parent is a's parent. */
    R2Vector operate(const R2Vector& a, const R2Vector& b, const R2VectorSpace& vs) const override;
    bool is_associative(const R2VectorSpace& vs) const override;
    bool is_commutative(const R2VectorSpace& vs) const override;
};

/** @brief Scalar multiplication in R^2; the scalar is read from `scalar_as_vector.x()`. */
class R2ScalarMultiplication : public AlgebraicOperation<R2Vector, R2VectorSpace> {
public:
    /// The binary operation, named "R2ScalarMultiplication".
    R2ScalarMultiplication();
    /** @brief v scaled by the scalar `scalar_as_vector.x()`. */
    R2Vector operate(const R2Vector& v, const R2Vector& scalar_as_vector, const R2VectorSpace& vs) const override;
    bool is_associative(const R2VectorSpace& vs) const override;
    bool is_commutative(const R2VectorSpace& vs) const override;
};

/**
 * @brief Example: the plane R^2. Infinite, so `order()` is 0.
 *
 * Ownership: its vectors share ownership of the space itself, so create it with `std::make_shared<R2VectorSpace>()`.
 */
class R2VectorSpace : public VectorSpace<R2VectorSpace, R2Vector, double>, public std::enable_shared_from_this<R2VectorSpace> {
    R2Addition add_op_;
    R2ScalarMultiplication scalar_mul_op_;
public:
    /// The plane R^2, named "R^2" (order 0 = infinite).
    R2VectorSpace();
    const AlgebraicOperation<R2Vector, R2VectorSpace>& addition_op() const override;
    const AlgebraicOperation<R2Vector, R2VectorSpace>& scalar_multiplication_op() const override;
    /** @brief Always true: every (x, y) is in R^2. */
    bool contains(const R2Vector& element) const override;
    /** @brief Not all elements (there are infinitely many): the 9 points with x, y in {-1, 0, 1}. */
    std::vector<R2Vector> elements() const override;
    /** @brief This space as a shared pointer, for vectors to point to. @throws std::logic_error if it isn't held by one. */
    std::shared_ptr<const R2VectorSpace> self() const;
};

/** @brief Example: a vector (x, y) in R^2. */
class R2Vector : public AlgebraicElement<R2Vector, R2VectorSpace> {
    double x_, y_;
public:
    /** @param parent the space this vector belongs to. @param x first coordinate. @param y second coordinate. */
    R2Vector(std::shared_ptr<const R2VectorSpace> parent, double x, double y);
    /// First coordinate.
    double x() const;
    /// Second coordinate.
    double y() const;
    /** @brief `*this + other`, via the space's addition operation. */
    R2Vector add(const R2Vector& other, const R2VectorSpace& vs) const;
    /** @brief `scalar * *this`, computed directly. */
    R2Vector scalar_multiply(double scalar, const R2VectorSpace& vs) const;
    /** @brief Coordinate-wise equality within 1e-9. */
    bool equals(const R2Vector& other) const override;
    /** @brief Vector addition: same as `add()`. */
    R2Vector operate(const R2Vector& other, const R2VectorSpace& vs) const override;
};

} // namespace example

} // namespace abstract_algebra
} // namespace cppmath
