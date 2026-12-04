#pragma once
#include "cppmath/linalg/matrix.hpp"
#include "cppmath/linalg/vector.hpp"
#include <string>

namespace cppmath {
namespace abstract_algebra {

/**
 * @brief A quaternion w + xi + yj + zk: an element of Hamilton's division ring ℍ.
 *
 * The units multiply by Hamilton's rule i² = j² = k² = ijk = -1, so ij = k but ji = -k: multiplication is
 * associative but **not commutative**. Every nonzero quaternion has an inverse, which makes ℍ a division ring
 * (a skew field), the noncommutative cousin of ℝ and ℂ.
 *
 * Unit quaternions (norm 1) represent rotations of ℝ³: q rotates v to q v q⁻¹, the product of two quaternions is the
 * rotation that does one after the other, and q and -q are the same rotation (a double cover of the rotation group).
 *
 * A plain value type: four doubles, immutable through its interface, compared exactly by `==`.
 * There is no `operator/` between quaternions, because p q⁻¹ and q⁻¹ p differ; write the one you mean.
 */
class Quaternion {
public:
    /** @brief w + xi + yj + zk; the default is 0. */
    constexpr Quaternion(double w = 0, double x = 0, double y = 0, double z = 0) : w_(w), x_(x), y_(y), z_(z) {}

    /// The unit i.
    static constexpr Quaternion i() { return {0, 1, 0, 0}; }
    /// The unit j.
    static constexpr Quaternion j() { return {0, 0, 1, 0}; }
    /// The unit k.
    static constexpr Quaternion k() { return {0, 0, 0, 1}; }
    /** @brief The pure quaternion xi + yj + zk of a vector (x, y, z). @throws std::invalid_argument unless v has 3 components. */
    static Quaternion pure(const linalg::Vector& v);
    /**
     * @brief The unit quaternion cos(θ/2) + sin(θ/2)(axis / |axis|): the rotation by `angle` θ about `axis`, counterclockwise
     *        when the axis points at the viewer.
     * @throws std::invalid_argument unless the axis has 3 components and is not zero.
     */
    static Quaternion from_axis_angle(const linalg::Vector& axis, double angle);
    /**
     * @brief The unit quaternion (with w >= 0) of a rotation matrix.
     *
     * Uses the largest of w², x², y², z² that the matrix determines, so it stays accurate near 180° turns.
     * The matrix is assumed to be a rotation; it isn't checked.
     * @throws std::invalid_argument unless the matrix is 3 × 3.
     */
    static Quaternion from_matrix(const linalg::Matrix<double>& rotation);

    /// The real part w.
    double w() const { return w_; }
    /// The coefficient of i.
    double x() const { return x_; }
    /// The coefficient of j.
    double y() const { return y_; }
    /// The coefficient of k.
    double z() const { return z_; }
    /// The vector part (x, y, z).
    linalg::Vector vector() const { return {x_, y_, z_}; }

    /// Sum.
    Quaternion operator+(const Quaternion& o) const { return {w_ + o.w_, x_ + o.x_, y_ + o.y_, z_ + o.z_}; }
    /// Difference.
    Quaternion operator-(const Quaternion& o) const { return {w_ - o.w_, x_ - o.x_, y_ - o.y_, z_ - o.z_}; }
    /// Additive inverse.
    Quaternion operator-() const { return {-w_, -x_, -y_, -z_}; }
    /**
     * @brief Hamilton product. With p = (a, u) and q = (b, v) split into real and vector parts,
     *        pq = (ab - u·v, a v + b u + u × v). The cross product is what makes pq and qp differ.
     */
    Quaternion operator*(const Quaternion& o) const;
    /// Every coefficient times s.
    Quaternion operator*(double s) const { return {w_ * s, x_ * s, y_ * s, z_ * s}; }
    /** @brief Every coefficient divided by s. @throws std::invalid_argument if s is 0. */
    Quaternion operator/(double s) const;
    /// Same coefficients, exactly.
    bool operator==(const Quaternion& o) const { return w_ == o.w_ && x_ == o.x_ && y_ == o.y_ && z_ == o.z_; }
    /// Some coefficient differs.
    bool operator!=(const Quaternion& o) const { return !(*this == o); }
    /** @brief Whether every coefficient differs by at most `tolerance`. */
    bool approx_equal(const Quaternion& o, double tolerance = 1e-12) const;

    /** @brief w - xi - yj - zk. It reverses products: (pq)* = q* p*. */
    Quaternion conjugate() const { return {w_, -x_, -y_, -z_}; }
    /// w² + x² + y² + z², which equals q q*.
    double norm_squared() const { return w_ * w_ + x_ * x_ + y_ * y_ + z_ * z_; }
    /** @brief The length sqrt(w² + x² + y² + z²). It is multiplicative: |pq| = |p| |q|. */
    double norm() const;
    /// The four-dimensional dot product.
    double dot(const Quaternion& o) const { return w_ * o.w_ + x_ * o.x_ + y_ * o.y_ + z_ * o.z_; }
    /** @brief q* / |q|², so that q q⁻¹ = q⁻¹ q = 1. @throws std::invalid_argument for 0. */
    Quaternion inverse() const;
    /** @brief q / |q|. @throws std::invalid_argument for 0. */
    Quaternion normalized() const;

    /** @brief The angle, in [0, π], of the rotation that q represents. @throws std::invalid_argument for 0. */
    double angle() const;
    /**
     * @brief The unit axis of that rotation, oriented so that the angle is in [0, π].
     * @throws std::invalid_argument for a real quaternion, which is no rotation and has no axis.
     */
    linalg::Vector axis() const;
    /**
     * @brief q v q⁻¹: v rotated by the rotation q represents (q need not be a unit).
     * @throws std::invalid_argument if q is 0 or v doesn't have 3 components.
     */
    linalg::Vector rotate(const linalg::Vector& v) const;
    /** @brief The 3 × 3 rotation matrix of q / |q|. @throws std::invalid_argument for 0. */
    linalg::Matrix<double> to_matrix() const;

    /// Text such as `(1 + 2i - 3j + 0.5k)`.
    std::string toString() const;

private:
    double w_, x_, y_, z_;
};

/// s q, the same as q s (real numbers commute with every quaternion).
inline Quaternion operator*(double s, const Quaternion& q) { return q * s; }

/**
 * @brief Spherical linear interpolation between the rotations a and b: turns at constant angular speed along the
 *        shortest path, reaching a at t = 0 and b at t = 1.
 *
 * Both are normalised first, and b is negated if that is closer to a (q and -q are the same rotation).
 * @throws std::invalid_argument if a or b is 0.
 */
Quaternion slerp(const Quaternion& a, const Quaternion& b, double t);

/** @brief The exponential e^q = e^w (cos|v| + sin|v| v/|v|), for q = w + v with v pure. exp(p + q) = exp(p) exp(q) only when pq = qp. */
Quaternion exp(const Quaternion& q);
/**
 * @brief The principal logarithm: ln|q| + θ v/|v| with θ in [0, π], so that exp(log q) = q.
 *
 * For a negative real q every direction works; this returns ln|q| + πi.
 * @throws std::invalid_argument for 0.
 */
Quaternion log(const Quaternion& q);

} // namespace abstract_algebra
} // namespace cppmath
