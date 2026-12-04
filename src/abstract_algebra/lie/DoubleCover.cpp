#include "cppmath/abstract_algebra/lie/DoubleCover.hpp"

namespace cppmath {
namespace abstract_algebra {

geometry::Matrix3 double_cover(const Quaternion& q) { return q.to_matrix(); }

linalg::Vector double_cover_algebra(const Quaternion& v) { return {2 * v.x(), 2 * v.y(), 2 * v.z()}; }

} // namespace abstract_algebra
} // namespace cppmath
