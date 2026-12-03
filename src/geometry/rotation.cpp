#include "cppmath/geometry/rotation.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace cppmath {
namespace geometry {

namespace {
void require_3x3(const Matrix3& m, const char* what) {
    if (m.rows() != 3 || m.cols() != 3) throw std::invalid_argument(std::string(what) + ": the matrix must be 3 x 3");
}

Matrix3 from_rows(double a, double b, double c, double d, double e, double f, double g, double h, double i) {
    Matrix3 m(3, 3);
    m(0, 0) = a; m(0, 1) = b; m(0, 2) = c;
    m(1, 0) = d; m(1, 1) = e; m(1, 2) = f;
    m(2, 0) = g; m(2, 1) = h; m(2, 2) = i;
    return m;
}
} // namespace

Matrix3 rotation_x(double t) {
    const double c = std::cos(t), s = std::sin(t);
    return from_rows(1, 0, 0, 0, c, -s, 0, s, c);
}

Matrix3 rotation_y(double t) {
    const double c = std::cos(t), s = std::sin(t);
    return from_rows(c, 0, s, 0, 1, 0, -s, 0, c);
}

Matrix3 rotation_z(double t) {
    const double c = std::cos(t), s = std::sin(t);
    return from_rows(c, -s, 0, s, c, 0, 0, 0, 1);
}

Matrix3 rotation_matrix(const EulerAngles& a) {
    return rotation_z(a.yaw) * rotation_y(a.pitch) * rotation_x(a.roll);
}

EulerAngles euler_angles(const Matrix3& r) {
    require_3x3(r, "euler_angles");
    // Multiplied out, the first column is (cos y cos p, sin y cos p, -sin p) and the last row is
    // (-sin p, cos p sin r, cos p cos r). So pitch comes from r(2, 0), and yaw and roll from atan2s that
    // divide out cos p, which is exactly what can't be done when cos p = 0.
    const double cos_pitch = std::hypot(r(0, 0), r(1, 0));
    const double pitch = std::atan2(-r(2, 0), cos_pitch);
    if (cos_pitch > 1e-12) return {std::atan2(r(1, 0), r(0, 0)), pitch, std::atan2(r(2, 1), r(2, 2))};
    // Gimbal lock. The matrix is then the same for every yaw and roll with the same yaw - roll (pitch +90°) or
    // yaw + roll (pitch -90°), so set roll = 0. Then r(0, 1) = -sin yaw and r(1, 1) = cos yaw either way.
    return {std::atan2(-r(0, 1), r(1, 1)), pitch, 0.0};
}

Matrix3 euler_rate_axes(const EulerAngles& a) {
    // Yaw turns about the fixed z-axis. Pitch turns about y after the yaw: Rz(yaw) e_y. Roll turns about x after both:
    // Rz(yaw) Ry(pitch) e_x.
    const double cy = std::cos(a.yaw), sy = std::sin(a.yaw), cp = std::cos(a.pitch), sp = std::sin(a.pitch);
    return from_rows(0, -sy, cy * cp,
                     0, cy, sy * cp,
                     1, 0, -sp);
}

Matrix3 compose(const Matrix3& a, const Matrix3& b) {
    require_3x3(a, "compose");
    require_3x3(b, "compose");
    return a * b;
}

Matrix3 transpose(const Matrix3& m) {
    require_3x3(m, "transpose");
    Matrix3 t(3, 3);
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) t(i, j) = m(j, i);
    return t;
}

linalg::Vector apply(const Matrix3& m, const linalg::Vector& v) {
    require_3x3(m, "apply");
    if (v.size() != 3) throw std::invalid_argument("apply: the vector needs 3 components");
    linalg::Vector out(3);
    for (std::size_t i = 0; i < 3; ++i) out[i] = m(i, 0) * v[0] + m(i, 1) * v[1] + m(i, 2) * v[2];
    return out;
}

double determinant(const Matrix3& m) {
    require_3x3(m, "determinant");
    return m(0, 0) * (m(1, 1) * m(2, 2) - m(1, 2) * m(2, 1)) - m(0, 1) * (m(1, 0) * m(2, 2) - m(1, 2) * m(2, 0)) +
           m(0, 2) * (m(1, 0) * m(2, 1) - m(1, 1) * m(2, 0));
}

double angle_between(const Matrix3& a, const Matrix3& b) {
    const Matrix3 d = compose(transpose(a), b);
    // trace = 1 + 2 cos θ; for the sine use the antisymmetric part, whose size is 2 sin θ. Together through atan2 this
    // stays accurate near 0 and π, where acos alone loses half the digits.
    const double cosine = (d(0, 0) + d(1, 1) + d(2, 2) - 1) / 2;
    const double sine = std::hypot(d(2, 1) - d(1, 2), std::hypot(d(0, 2) - d(2, 0), d(1, 0) - d(0, 1))) / 2;
    return std::atan2(sine, cosine);
}

double max_difference(const Matrix3& a, const Matrix3& b) {
    require_3x3(a, "max_difference");
    require_3x3(b, "max_difference");
    double worst = 0;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) worst = std::max(worst, std::fabs(a(i, j) - b(i, j)));
    return worst;
}

} // namespace geometry
} // namespace cppmath
