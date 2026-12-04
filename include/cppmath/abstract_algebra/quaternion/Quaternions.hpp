#pragma once
#include "cppmath/abstract_algebra/AlgebraicOperation.hpp"
#include "cppmath/abstract_algebra/group/FiniteGroup.hpp"
#include "cppmath/abstract_algebra/lie/LieAlgebra.hpp"
#include "cppmath/abstract_algebra/lie/LieGroup.hpp"
#include "cppmath/abstract_algebra/quaternion/Quaternion.hpp"
#include "cppmath/abstract_algebra/ring/Ring.hpp"

namespace cppmath {
namespace abstract_algebra {

class Quaternions;
class SU2Algebra;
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
 * @brief su(2), the Lie algebra of the unit quaternions: the pure quaternions xi + yj + zk, with [p, q] = pq - qp.
 *
 * pq - qp is twice the cross product of the vector parts, so su(2) is so(3) with the bracket doubled. A pure
 * quaternion v is a tangent vector to the 3-sphere at 1; exp(v) rotates space by 2|v| (see `UnitQuaternions`).
 */
class SU2Algebra : public LieAlgebra<SU2Algebra, Quaternion> {
public:
    /// The algebra su(2).
    SU2Algebra();
    const AlgebraicOperation<Quaternion, SU2Algebra>& bracket_op() const override { return bracket_; }
    std::size_t dimension() const override { return 3; }
    /** @brief (x, y, z); the real part is ignored. */
    std::vector<double> coordinates(const Quaternion& q) const override { return {q.x(), q.y(), q.z()}; }
    /** @brief xi + yj + zk. @throws std::invalid_argument unless there are 3 coordinates. */
    Quaternion from_coordinates(const std::vector<double>& c) const override;
    /** @brief Whether q is pure (real part exactly 0) with finite parts. */
    bool contains(const Quaternion& q) const override;

private:
    LieBracket<Quaternion, SU2Algebra> bracket_;
};

/**
 * @brief The unit quaternions under multiplication: the Lie group Sp(1) ≅ SU(2), the 3-sphere in ℍ.
 *
 * It maps onto the rotation group SO(3), two to one: q and -q give the same rotation. Non-abelian and infinite.
 * exp(v) = cos|v| + sin|v| v/|v| for a pure quaternion v, and log returns the v with |v| in [0, π]; at -1, where every
 * direction works, it returns πi.
 */
class UnitQuaternions : public LieGroup<UnitQuaternions, Quaternion, SU2Algebra> {
public:
    /**
     * @param tolerance how far from 1 a norm may be for `contains`, and how close two elements must be to be equal.
     * @throws std::invalid_argument if the tolerance is negative or NaN.
     */
    explicit UnitQuaternions(double tolerance = 1e-12);
    const AlgebraicOperation<Quaternion, UnitQuaternions>& operation() const override { return op_; }
    const SU2Algebra& algebra() const override { return algebra_; }
    bool is_abelian() const override { return false; }
    /** @brief The group inverse, which for a unit quaternion is its conjugate. */
    Quaternion inverse(const Quaternion& a) const override { return a.conjugate(); }
    /** @brief cos|v| + sin|v| v/|v|. */
    Quaternion exp(const Quaternion& v) const override;
    /** @brief The pure quaternion v with |v| in [0, π] and exp(v) = q / |q|. @throws std::invalid_argument for 0. */
    Quaternion log(const Quaternion& q) const override;
    /** @brief The angle between a and b on the 3-sphere, in [0, π] (so distance(q, -q) = π). */
    double distance(const Quaternion& a, const Quaternion& b) const override;
    /** @brief q v q⁻¹, which rotates the vector part of v. */
    Quaternion adjoint(const Quaternion& q, const Quaternion& v) const override;
    /** @brief Whether the norm is 1, to within the tolerance. */
    bool contains(const Quaternion& q) const override;
    /** @brief A sample: the quaternion group Q₈ = {±1, ±i, ±j, ±k}, a finite subgroup. */
    std::vector<Quaternion> elements() const override;

private:
    SU2Algebra algebra_;
    UnitQuaternionProduct op_;
};

/** @brief Example concrete structures for tests and demos; not part of the abstract hierarchy. */
namespace example {

class QuaternionGroup;

/** @brief Multiplication in Q₈. Associative, not commutative; identity 1. */
class QuaternionGroupProduct : public AlgebraicOperation<Quaternion, QuaternionGroup> {
public:
    /// The binary operation, named "QuaternionGroupProduct".
    QuaternionGroupProduct() : AlgebraicOperation("QuaternionGroupProduct", 2) {}
    Quaternion operate(const Quaternion& a, const Quaternion& b, const QuaternionGroup&) const override { return a * b; }
    bool is_associative(const QuaternionGroup&) const override { return true; }
    bool is_commutative(const QuaternionGroup&) const override { return false; }
    bool has_identity(const QuaternionGroup&) const override { return true; }
    Quaternion identity(const QuaternionGroup&) const override { return Quaternion(1); }
};

/**
 * @brief The quaternion group Q₈ = {±1, ±i, ±j, ±k}: a finite group whose elements are plain `Quaternion` values.
 *
 * The smallest non-abelian group all of whose subgroups are normal. Its products are exact, so equality is exact.
 */
class QuaternionGroup : public FiniteGroup<QuaternionGroup, Quaternion> {
public:
    /// Q₈, named "Q_8" (order 8).
    QuaternionGroup() : FiniteGroup("Q_8", 8) {}
    const AlgebraicOperation<Quaternion, QuaternionGroup>& operation() const override { return op_; }
    /** @brief The conjugate, which is the inverse of a unit quaternion. */
    Quaternion inverse(const Quaternion& a) const override { return a.conjugate(); }
    /** @brief Exact equality. */
    bool equal(const Quaternion& a, const Quaternion& b) const override { return a == b; }
    bool is_abelian() const override { return false; }
    /** @brief Whether q is one of the eight. */
    bool contains(const Quaternion& q) const override;
    /** @brief 1, -1, i, -i, j, -j, k, -k. */
    std::vector<Quaternion> elements() const override;

private:
    QuaternionGroupProduct op_;
};

} // namespace example

} // namespace abstract_algebra
} // namespace cppmath
