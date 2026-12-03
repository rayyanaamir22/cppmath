#pragma once
#include "cppmath/linalg/matrix.hpp"
#include "cppmath/linalg/vector.hpp"

/**
 * @brief Rotations of ℝ³ as matrices, and Euler angles.
 */
namespace cppmath {
namespace geometry {

/// A 3 × 3 matrix; the rotations here are orthogonal with determinant 1.
using Matrix3 = linalg::Matrix<double>;

/** @brief The rotation by `angle` (radians) about the x-axis, counterclockwise seen from +x. */
Matrix3 rotation_x(double angle);
/** @brief The rotation by `angle` about the y-axis. */
Matrix3 rotation_y(double angle);
/** @brief The rotation by `angle` about the z-axis. */
Matrix3 rotation_z(double angle);

/**
 * @brief An orientation as three angles, in radians: yaw about z, then pitch about the new y, then roll about the
 *        newest x (the aerospace Z-Y-X convention).
 *
 * The matrix is Rz(yaw) Ry(pitch) Rx(roll). Three angles for a three-dimensional set of rotations, but the description
 * breaks down at pitch = ±90° (**gimbal lock**): there yaw and roll turn about the same axis, only yaw - roll (or
 * yaw + roll) matters, and one direction of turning can't be reached by any small change of the angles.
 */
struct EulerAngles {
    double yaw;    ///< about z, in (-π, π]
    double pitch;  ///< about y, in [-π/2, π/2]
    double roll;   ///< about x, in (-π, π]
};

/** @brief Rz(yaw) Ry(pitch) Rx(roll). */
Matrix3 rotation_matrix(const EulerAngles& angles);

/**
 * @brief Euler angles of a rotation matrix, with pitch in [-π/2, π/2].
 *
 * Away from gimbal lock the answer is unique. At pitch = ±90° every split of the free combination between yaw and
 * roll gives the same matrix; this returns roll = 0. Close to it, the angles are badly conditioned: a tiny change of
 * the matrix can change yaw and roll a lot.
 * @throws std::invalid_argument unless the matrix is 3 × 3.
 */
EulerAngles euler_angles(const Matrix3& rotation);

/**
 * @brief The axes that turning each Euler angle rotates about, at these angles, as the columns of a matrix
 *        (in fixed-space coordinates: yaw, pitch, roll).
 *
 * A small change d of the angles turns the body by the angular velocity J d. The determinant of J is -cos(pitch):
 * at gimbal lock the three columns lie in a plane, so turning about the normal of that plane needs no small change of
 * the angles at all.
 */
Matrix3 euler_rate_axes(const EulerAngles& angles);

/** @brief The product a b. @throws std::invalid_argument unless both are 3 × 3. */
Matrix3 compose(const Matrix3& a, const Matrix3& b);
/** @brief The transpose, which is the inverse of a rotation. @throws std::invalid_argument unless it is 3 × 3. */
Matrix3 transpose(const Matrix3& m);
/** @brief m v. @throws std::invalid_argument unless m is 3 × 3 and v has 3 components. */
linalg::Vector apply(const Matrix3& m, const linalg::Vector& v);
/** @brief The determinant. @throws std::invalid_argument unless m is 3 × 3. */
double determinant(const Matrix3& m);
/**
 * @brief The angle, in [0, π], of the rotation that takes a to b: how different two orientations are.
 * @throws std::invalid_argument unless both are 3 × 3.
 */
double angle_between(const Matrix3& a, const Matrix3& b);
/** @brief The largest difference between corresponding entries. @throws std::invalid_argument unless both are 3 × 3. */
double max_difference(const Matrix3& a, const Matrix3& b);

} // namespace geometry
} // namespace cppmath
