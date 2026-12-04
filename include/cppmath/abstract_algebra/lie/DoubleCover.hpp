#pragma once
#include "cppmath/abstract_algebra/lie/Rotation.hpp"
#include "cppmath/abstract_algebra/quaternion/Quaternions.hpp"

namespace cppmath {
namespace abstract_algebra {

/**
 * @brief The double cover SU(2) → SO(3): a unit quaternion q to the rotation v ↦ q v q⁻¹.
 *
 * A homomorphism onto SO(3) whose kernel is {1, -1}, so q and -q give the same rotation, and SO(3) ≅ SU(2)/{±1}.
 * Topologically, SU(2) is the 3-sphere and SO(3) is it with opposite points glued: a loop of rotations by 360° can't
 * be shrunk to a point in SO(3), but twice round can (the "belt trick").
 * @throws std::invalid_argument if q is 0.
 */
geometry::Matrix3 double_cover(const Quaternion& q);

/**
 * @brief Its differential su(2) → so(3), an isomorphism of Lie algebras: the pure quaternion v to the angular velocity 2v.
 *
 * The factor 2 is the half angle: exp(v) rotates by 2|v|. So double_cover(exp(v)) = exp(double_cover_algebra(v)).
 */
linalg::Vector double_cover_algebra(const Quaternion& v);

} // namespace abstract_algebra
} // namespace cppmath
