#include "cppmath/abstract_algebra/quaternion/Quaternion.hpp"
#include "cppmath/abstract_algebra/quaternion/Quaternions.hpp"
#include "cppmath/utils/format.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cppmath {
namespace abstract_algebra {

namespace {
void require_3d(const linalg::Vector& v, const char* what) {
    if (v.size() != 3) throw std::invalid_argument(std::string(what) + ": the vector needs 3 components");
}
void require_nonzero(const Quaternion& q, const char* what) {
    if (q == Quaternion(0)) throw std::invalid_argument(std::string(what) + ": the quaternion is 0");
}
} // namespace

Quaternion Quaternion::pure(const linalg::Vector& v) {
    require_3d(v, "Quaternion::pure");
    return {0, v[0], v[1], v[2]};
}

Quaternion Quaternion::from_axis_angle(const linalg::Vector& axis, double angle) {
    require_3d(axis, "Quaternion::from_axis_angle");
    const double length = axis.magnitude();
    if (length == 0) throw std::invalid_argument("Quaternion::from_axis_angle: the axis is the zero vector");
    // Half the angle: q v q⁻¹ applies q twice, once from each side.
    const double s = std::sin(angle / 2) / length;
    return {std::cos(angle / 2), axis[0] * s, axis[1] * s, axis[2] * s};
}

Quaternion Quaternion::from_matrix(const linalg::Matrix<double>& r) {
    if (r.rows() != 3 || r.cols() != 3) throw std::invalid_argument("Quaternion::from_matrix: the matrix must be 3 x 3");
    // The diagonal gives each of 4w², 4x², 4y², 4z² as a sum; the off-diagonal entries give the products 4wx, 4xy, ...
    // Take the square root of the largest and divide the products by it, so we never divide by something small.
    const double trace = r(0, 0) + r(1, 1) + r(2, 2);
    const double squares[4] = {1 + trace, 1 + r(0, 0) - r(1, 1) - r(2, 2), 1 - r(0, 0) + r(1, 1) - r(2, 2),
                               1 - r(0, 0) - r(1, 1) + r(2, 2)};
    const int largest = static_cast<int>(std::max_element(squares, squares + 4) - squares);
    const double s = 2 * std::sqrt(squares[largest]);   // 4 times that component
    Quaternion q;
    switch (largest) {
        case 0: q = {s / 4, (r(2, 1) - r(1, 2)) / s, (r(0, 2) - r(2, 0)) / s, (r(1, 0) - r(0, 1)) / s}; break;
        case 1: q = {(r(2, 1) - r(1, 2)) / s, s / 4, (r(0, 1) + r(1, 0)) / s, (r(0, 2) + r(2, 0)) / s}; break;
        case 2: q = {(r(0, 2) - r(2, 0)) / s, (r(0, 1) + r(1, 0)) / s, s / 4, (r(1, 2) + r(2, 1)) / s}; break;
        default: q = {(r(1, 0) - r(0, 1)) / s, (r(0, 2) + r(2, 0)) / s, (r(1, 2) + r(2, 1)) / s, s / 4}; break;
    }
    return q.w() < 0 ? -q : q;
}

Quaternion Quaternion::operator*(const Quaternion& o) const {
    return {w_ * o.w_ - x_ * o.x_ - y_ * o.y_ - z_ * o.z_,
            w_ * o.x_ + x_ * o.w_ + y_ * o.z_ - z_ * o.y_,
            w_ * o.y_ - x_ * o.z_ + y_ * o.w_ + z_ * o.x_,
            w_ * o.z_ + x_ * o.y_ - y_ * o.x_ + z_ * o.w_};
}

Quaternion Quaternion::operator/(double s) const {
    if (s == 0) throw std::invalid_argument("Quaternion: division by 0");
    return {w_ / s, x_ / s, y_ / s, z_ / s};
}

bool Quaternion::approx_equal(const Quaternion& o, double tolerance) const {
    return std::fabs(w_ - o.w_) <= tolerance && std::fabs(x_ - o.x_) <= tolerance &&
           std::fabs(y_ - o.y_) <= tolerance && std::fabs(z_ - o.z_) <= tolerance;
}

double Quaternion::norm() const {
    return std::hypot(std::hypot(w_, x_), std::hypot(y_, z_));   // no overflow in the squares
}

Quaternion Quaternion::inverse() const {
    require_nonzero(*this, "Quaternion::inverse");
    const double n = norm();
    return conjugate() / n / n;
}

Quaternion Quaternion::normalized() const {
    require_nonzero(*this, "Quaternion::normalized");
    return *this / norm();
}

double Quaternion::angle() const {
    require_nonzero(*this, "Quaternion::angle");
    // w = |q| cos(θ/2) and |vector| = |q| sin(θ/2); atan2 is accurate for every angle, unlike acos(w).
    const double v = std::hypot(x_, std::hypot(y_, z_));
    return 2 * std::atan2(v, std::fabs(w_));
}

linalg::Vector Quaternion::axis() const {
    const double v = std::hypot(x_, std::hypot(y_, z_));
    if (v == 0) throw std::invalid_argument("Quaternion::axis: a real quaternion is not a rotation about any axis");
    const double s = (w_ < 0 ? -1 : 1) / v;   // -q is the same rotation; pick the sign whose angle is at most π
    return {x_ * s, y_ * s, z_ * s};
}

linalg::Vector Quaternion::rotate(const linalg::Vector& v) const {
    require_3d(v, "Quaternion::rotate");
    return ((*this) * pure(v) * inverse()).vector();
}

linalg::Matrix<double> Quaternion::to_matrix() const {
    const Quaternion q = normalized();
    const double w = q.w_, x = q.x_, y = q.y_, z = q.z_;
    linalg::Matrix<double> m(3, 3);
    // Column j is q e_j q⁻¹, the image of the j-th basis vector.
    m(0, 0) = 1 - 2 * (y * y + z * z); m(0, 1) = 2 * (x * y - w * z);     m(0, 2) = 2 * (x * z + w * y);
    m(1, 0) = 2 * (x * y + w * z);     m(1, 1) = 1 - 2 * (x * x + z * z); m(1, 2) = 2 * (y * z - w * x);
    m(2, 0) = 2 * (x * z - w * y);     m(2, 1) = 2 * (y * z + w * x);     m(2, 2) = 1 - 2 * (x * x + y * y);
    return m;
}

std::string Quaternion::toString() const {
    std::string out = "(" + utils::format_number(w_);
    const double parts[3] = {x_, y_, z_};
    const char* units[3] = {"i", "j", "k"};
    for (int n = 0; n < 3; ++n)
        out += (std::signbit(parts[n]) ? " - " : " + ") + utils::format_number(std::fabs(parts[n])) + units[n];
    return out + ")";
}

Quaternion exp(const Quaternion& q) {
    const double s = std::hypot(q.x(), std::hypot(q.y(), q.z()));
    const double scale = std::exp(q.w());
    if (s == 0) return Quaternion(scale);
    const double f = scale * std::sin(s) / s;
    return {scale * std::cos(s), q.x() * f, q.y() * f, q.z() * f};
}

Quaternion log(const Quaternion& q) {
    if (q == Quaternion(0)) throw std::invalid_argument("log: the quaternion is 0");
    const double s = std::hypot(q.x(), std::hypot(q.y(), q.z()));
    const double real = std::log(q.norm());
    if (s == 0) return q.w() > 0 ? Quaternion(real) : Quaternion(real, 3.14159265358979323846, 0, 0);
    const double f = std::atan2(s, q.w()) / s;   // the angle θ in [0, π] with q = |q| (cos θ + sin θ v/|v|)
    return {real, q.x() * f, q.y() * f, q.z() * f};
}

Quaternion slerp(const Quaternion& a, const Quaternion& b, double t) {
    const Quaternion p = a.normalized();
    Quaternion q = b.normalized();
    double cosine = p.dot(q);
    if (cosine < 0) {   // -q is the same rotation and closer: go the short way round
        q = -q;
        cosine = -cosine;
    }
    // The angle between p and q in 4-D, computed with atan2 to stay accurate when it is small.
    const double half = std::atan2((q - p * cosine).norm(), cosine);
    if (half < 1e-9) return (p * (1 - t) + q * t).normalized();   // nearly equal: a straight line is as good
    return (p * std::sin((1 - t) * half) + q * std::sin(t * half)) / std::sin(half);
}

// ---- Structures ----------------------------------------------------------------------------------

bool Quaternions::contains(const Quaternion& q) const {
    return std::isfinite(q.w()) && std::isfinite(q.x()) && std::isfinite(q.y()) && std::isfinite(q.z());
}

std::vector<Quaternion> Quaternions::elements() const {
    return {Quaternion(0), Quaternion(1), Quaternion(-1), Quaternion::i(), -Quaternion::i(),
            Quaternion::j(), -Quaternion::j(), Quaternion::k(), -Quaternion::k()};
}

SU2Algebra::SU2Algebra()
    : LieAlgebra("su(2)", 0), bracket_("SU2Bracket", [](const Quaternion& p, const Quaternion& q) { return p * q - q * p; }) {}

Quaternion SU2Algebra::from_coordinates(const std::vector<double>& c) const {
    if (c.size() != 3) throw std::invalid_argument("su(2): needs 3 coordinates");
    return {0, c[0], c[1], c[2]};
}

bool SU2Algebra::contains(const Quaternion& q) const { return q.w() == 0 && LieAlgebra::contains(q); }

UnitQuaternions::UnitQuaternions(double tolerance) : LieGroup("Sp(1)", tolerance) {}

Quaternion UnitQuaternions::exp(const Quaternion& v) const { return abstract_algebra::exp(Quaternion(0, v.x(), v.y(), v.z())); }

Quaternion UnitQuaternions::log(const Quaternion& q) const {
    const Quaternion l = abstract_algebra::log(q.normalized());
    return {0, l.x(), l.y(), l.z()};
}

double UnitQuaternions::distance(const Quaternion& a, const Quaternion& b) const {
    const Quaternion d = a.conjugate() * b;   // the rotation from a to b, so its angle from 1
    return std::atan2(std::hypot(d.x(), std::hypot(d.y(), d.z())), d.w());
}

Quaternion UnitQuaternions::adjoint(const Quaternion& q, const Quaternion& v) const {
    const Quaternion r = q * Quaternion(0, v.x(), v.y(), v.z()) * q.inverse();
    return {0, r.x(), r.y(), r.z()};   // the real part is 0 up to rounding; keep it exactly 0
}

bool UnitQuaternions::contains(const Quaternion& q) const { return std::fabs(q.norm() - 1) <= tolerance(); }

std::vector<Quaternion> UnitQuaternions::elements() const {
    return {Quaternion(1), Quaternion(-1), Quaternion::i(), -Quaternion::i(),
            Quaternion::j(), -Quaternion::j(), Quaternion::k(), -Quaternion::k()};
}

namespace example {

bool QuaternionGroup::contains(const Quaternion& q) const {
    for (const Quaternion& e : elements())
        if (e == q) return true;
    return false;
}

std::vector<Quaternion> QuaternionGroup::elements() const {
    return {Quaternion(1), Quaternion(-1), Quaternion::i(), -Quaternion::i(),
            Quaternion::j(), -Quaternion::j(), Quaternion::k(), -Quaternion::k()};
}

} // namespace example

} // namespace abstract_algebra
} // namespace cppmath
