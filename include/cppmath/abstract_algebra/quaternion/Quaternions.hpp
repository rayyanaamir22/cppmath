#pragma once
#include "cppmath/abstract_algebra/AlgebraicOperation.hpp"
#include "cppmath/abstract_algebra/group/Group.hpp"
#include "cppmath/abstract_algebra/quaternion/Quaternion.hpp"
#include "cppmath/abstract_algebra/ring/Ring.hpp"

namespace cppmath {
namespace abstract_algebra {

class Quaternions;
class UnitQuaternions;

// Elements here are `Quaternion` values rather than subclasses of `AlgebraicElement`: a quaternion is
// determined by its four coefficients, and doesn't need a parent pointer or an integer `value()`.

/** @brief Addition in ℍ. Associative and commutative; identity 0. */
class QuaternionAddition : public AlgebraicOperation<Quaternion, Quaternions> {
public:
    /// The binary operation, named "QuaternionAddition".
    QuaternionAddition() : AlgebraicOperation("QuaternionAddition", 2) {}
    Quaternion operate(const Quaternion& a, const Quaternion& b, const Quaternions&) const override { return a + b; }
    bool is_associative(const Quaternions&) const override { return true; }
    bool is_commutative(const Quaternions&) const override { return true; }
    bool has_identity(const Quaternions&) const override { return true; }
    Quaternion identity(const Quaternions&) const override { return Quaternion(0); }
};

/** @brief The Hamilton product in ℍ. Associative but **not commutative**; identity 1. */
class QuaternionMultiplication : public AlgebraicOperation<Quaternion, Quaternions> {
public:
    /// The binary operation, named "QuaternionMultiplication".
    QuaternionMultiplication() : AlgebraicOperation("QuaternionMultiplication", 2) {}
    Quaternion operate(const Quaternion& a, const Quaternion& b, const Quaternions&) const override { return a * b; }
    bool is_associative(const Quaternions&) const override { return true; }
    bool is_commutative(const Quaternions&) const override { return false; }
    bool has_identity(const Quaternions&) const override { return true; }
    Quaternion identity(const Quaternions&) const override { return Quaternion(1); }
};

/**
 * @brief Hamilton's quaternions ℍ: a ring in which every nonzero element has an inverse (a division ring).
 *
 * It is not a Field, because multiplication isn't commutative. Its centre, the elements that commute with all
 * others, is ℝ. Infinite, so `order()` is 0.
 */
class Quaternions : public Ring<Quaternions, Quaternion> {
public:
    /// The division ring ℍ, named "H".
    Quaternions() : Ring("H", 0) {}
    const AlgebraicOperation<Quaternion, Quaternions>& addition_op() const override { return add_; }
    const AlgebraicOperation<Quaternion, Quaternions>& multiplication_op() const override { return mul_; }
    /** @brief The multiplicative inverse, which every nonzero element has. @throws std::invalid_argument for 0. */
    Quaternion inverse(const Quaternion& a) const { return a.inverse(); }
    /** @brief Whether every coefficient is finite. */
    bool contains(const Quaternion& q) const override;
    /** @brief A sample: 0, 1, i, j, k and their negatives (ℍ is infinite). */
    std::vector<Quaternion> elements() const override;

private:
    QuaternionAddition add_;
    QuaternionMultiplication mul_;
};

/** @brief The Hamilton product restricted to unit quaternions. Associative, not commutative; identity 1. */
class UnitQuaternionProduct : public AlgebraicOperation<Quaternion, UnitQuaternions> {
public:
    /// The binary operation, named "UnitQuaternionProduct".
    UnitQuaternionProduct() : AlgebraicOperation("UnitQuaternionProduct", 2) {}
    Quaternion operate(const Quaternion& a, const Quaternion& b, const UnitQuaternions&) const override { return a * b; }
    bool is_associative(const UnitQuaternions&) const override { return true; }
    bool is_commutative(const UnitQuaternions&) const override { return false; }
    bool has_identity(const UnitQuaternions&) const override { return true; }
    Quaternion identity(const UnitQuaternions&) const override { return Quaternion(1); }
};

/**
 * @brief The unit quaternions under multiplication: the group Sp(1) ≅ SU(2), the 3-sphere in ℍ.
 *
 * It maps onto the rotation group SO(3), two to one: q and -q give the same rotation. Non-abelian and infinite.
 */
class UnitQuaternions : public Group<UnitQuaternions, Quaternion> {
public:
    /**
     * @param tolerance how far from 1 a norm may be for `contains`, to allow for rounding.
     * @throws std::invalid_argument if the tolerance is negative or NaN.
     */
    explicit UnitQuaternions(double tolerance = 1e-12);
    const AlgebraicOperation<Quaternion, UnitQuaternions>& operation() const override { return op_; }
    bool is_abelian() const override { return false; }
    /** @brief The group inverse, which for a unit quaternion is its conjugate. */
    Quaternion inverse(const Quaternion& a) const { return a.conjugate(); }
    /** @brief Whether the norm is 1, to within the tolerance. */
    bool contains(const Quaternion& q) const override;
    /** @brief A sample: the quaternion group Q₈ = {±1, ±i, ±j, ±k}, a finite subgroup. */
    std::vector<Quaternion> elements() const override;

private:
    UnitQuaternionProduct op_;
    double tolerance_;
};

} // namespace abstract_algebra
} // namespace cppmath
