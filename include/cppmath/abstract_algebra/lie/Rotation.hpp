#pragma once
#include "cppmath/abstract_algebra/lie/LieAlgebra.hpp"
#include "cppmath/abstract_algebra/lie/LieGroup.hpp"
#include "cppmath/geometry/rotation.hpp"
#include "cppmath/linalg/vector.hpp"

namespace cppmath {
namespace abstract_algebra {

class SO2Algebra;
class SO2;
class SO3Algebra;
class SO3;

/** @brief so(2), the Lie algebra of plane rotations: ℝ, an angular speed, with the zero bracket (SO(2) is abelian). */
class SO2Algebra : public LieAlgebra<SO2Algebra, double> {
public:
    /// The algebra so(2).
    SO2Algebra();
    const AlgebraicOperation<double, SO2Algebra>& bracket_op() const override { return bracket_; }
    std::size_t dimension() const override { return 1; }
    std::vector<double> coordinates(const double& x) const override { return {x}; }
    /** @brief The single coordinate. @throws std::invalid_argument unless there is exactly one. */
    double from_coordinates(const std::vector<double>& c) const override;

private:
    LieBracket<double, SO2Algebra> bracket_;
};

/**
 * @brief SO(2), the rotations of the plane, as angles in (-π, π]. Abelian, and a circle as a manifold.
 *
 * exp is the angle itself (taken mod 2π), and log picks the representative in (-π, π].
 */
class SO2 : public LieGroup<SO2, double, SO2Algebra> {
public:
    /** @param tolerance the angle within which two rotations are equal. @throws std::invalid_argument if negative. */
    explicit SO2(double tolerance = 1e-12);
    const AlgebraicOperation<double, SO2>& operation() const override { return product_; }
    const SO2Algebra& algebra() const override { return algebra_; }
    double inverse(const double& a) const override;
    bool is_abelian() const override { return true; }
    double exp(const double& x) const override;
    double log(const double& g) const override;
    /** @brief The angle between the two rotations, in [0, π]. */
    double distance(const double& a, const double& b) const override;
    /** @brief x itself: SO(2) is abelian, so conjugating changes nothing. */
    double adjoint(const double& g, const double& x) const override;
    /** @brief Whether the angle is finite. */
    bool contains(const double& a) const override;
    /** @brief A sample: multiples of π/4. */
    std::vector<double> elements() const override;

private:
    SO2Algebra algebra_;
    LieGroupProduct<double, SO2> product_;
};

/**
 * @brief so(3), the Lie algebra of rotations of space: angular velocities ω ∈ ℝ³, with the cross product as bracket.
 *
 * A vector ω stands for the skew-symmetric matrix `hat(ω)`, with hat(ω) v = ω × v; the bracket of matrices,
 * AB - BA, corresponds to ω × η.
 */
class SO3Algebra : public LieAlgebra<SO3Algebra, linalg::Vector> {
public:
    /// The algebra so(3).
    SO3Algebra();
    const AlgebraicOperation<linalg::Vector, SO3Algebra>& bracket_op() const override { return bracket_; }
    std::size_t dimension() const override { return 3; }
    /** @brief The components. @throws std::invalid_argument unless the vector has 3 of them. */
    std::vector<double> coordinates(const linalg::Vector& x) const override;
    /** @brief The vector. @throws std::invalid_argument unless there are 3 coordinates. */
    linalg::Vector from_coordinates(const std::vector<double>& c) const override;

private:
    LieBracket<linalg::Vector, SO3Algebra> bracket_;
};

/**
 * @brief SO(3), the rotations of space, as 3 × 3 rotation matrices (orthogonal, determinant 1). Non-abelian.
 *
 * exp is Rodrigues' formula: exp(ω) rotates by |ω| radians about ω. log returns the ω with |ω| in [0, π]. At exactly
 * π, ω and -ω give the same rotation and either is returned.
 */
class SO3 : public LieGroup<SO3, geometry::Matrix3, SO3Algebra> {
public:
    /** @param tolerance the angle within which two rotations are equal. @throws std::invalid_argument if negative. */
    explicit SO3(double tolerance = 1e-9);
    const AlgebraicOperation<geometry::Matrix3, SO3>& operation() const override { return product_; }
    const SO3Algebra& algebra() const override { return algebra_; }
    /** @brief The transpose, which is the inverse of a rotation. @throws std::invalid_argument unless 3 × 3. */
    geometry::Matrix3 inverse(const geometry::Matrix3& r) const override;
    bool is_abelian() const override { return false; }
    /** @brief Rodrigues' formula. @throws std::invalid_argument unless ω has 3 components. */
    geometry::Matrix3 exp(const linalg::Vector& omega) const override;
    /** @brief The rotation vector, through the rotation's quaternion so that it is accurate up to π. @throws std::invalid_argument unless 3 × 3. */
    linalg::Vector log(const geometry::Matrix3& r) const override;
    /** @brief The angle of the rotation from a to b, in [0, π]. @throws std::invalid_argument unless both are 3 × 3. */
    double distance(const geometry::Matrix3& a, const geometry::Matrix3& b) const override;
    /** @brief R ω: the angular velocity ω turned by R (since R hat(ω) Rᵀ = hat(R ω)). @throws std::invalid_argument on wrong sizes. */
    linalg::Vector adjoint(const geometry::Matrix3& r, const linalg::Vector& omega) const override;
    /** @brief Whether r is 3 × 3, orthogonal and of determinant 1, each to within 1e-9. */
    bool contains(const geometry::Matrix3& r) const override;
    /** @brief A sample: the identity and quarter and half turns about each axis. */
    std::vector<geometry::Matrix3> elements() const override;

private:
    SO3Algebra algebra_;
    LieGroupProduct<geometry::Matrix3, SO3> product_;
};

/** @brief The skew-symmetric matrix of ω, so that hat(ω) v = ω × v. @throws std::invalid_argument unless ω has 3 components. */
geometry::Matrix3 hat(const linalg::Vector& omega);
/** @brief The ω of a skew-symmetric matrix (the inverse of `hat`). @throws std::invalid_argument unless 3 × 3. */
linalg::Vector vee(const geometry::Matrix3& m);

} // namespace abstract_algebra
} // namespace cppmath
