#include "cppmath/abstract_algebra/lie/Rotation.hpp"
#include "cppmath/abstract_algebra/quaternion/Quaternion.hpp"
#include <cmath>
#include <stdexcept>

namespace cppmath {
namespace abstract_algebra {

namespace {
const double PI = 3.14159265358979323846;
double wrap(double angle) { return std::remainder(angle, 2 * PI); }   // into [-π, π]

geometry::Matrix3 identity3() {
    geometry::Matrix3 m(3, 3);
    for (std::size_t i = 0; i < 3; ++i) m(i, i) = 1;
    return m;
}
void require_3x3(const geometry::Matrix3& m, const char* what) {
    if (m.rows() != 3 || m.cols() != 3) throw std::invalid_argument(std::string(what) + ": the matrix must be 3 x 3");
}
} // namespace

// ---- SO(2) ------------------------------------------------------------------------------------------

SO2Algebra::SO2Algebra() : LieAlgebra("so(2)", 0), bracket_("SO2Bracket", [](const double&, const double&) { return 0.0; }) {}

double SO2Algebra::from_coordinates(const std::vector<double>& c) const {
    if (c.size() != 1) throw std::invalid_argument("so(2): needs one coordinate");
    return c[0];
}

SO2::SO2(double tolerance)
    : LieGroup("SO(2)", tolerance), product_("SO2Product", [](const double& a, const double& b) { return wrap(a + b); }, 0.0, true) {}

double SO2::inverse(const double& a) const { return wrap(-a); }
double SO2::exp(const double& x) const { return wrap(x); }
double SO2::log(const double& g) const { return wrap(g); }
double SO2::distance(const double& a, const double& b) const { return std::fabs(wrap(a - b)); }
double SO2::adjoint(const double&, const double& x) const { return x; }
bool SO2::contains(const double& a) const { return std::isfinite(a); }
std::vector<double> SO2::elements() const {
    std::vector<double> out;
    for (int k = -3; k <= 4; ++k) out.push_back(k * PI / 4);
    return out;
}

// ---- SO(3) ------------------------------------------------------------------------------------------

geometry::Matrix3 hat(const linalg::Vector& w) {
    if (w.size() != 3) throw std::invalid_argument("hat: the vector needs 3 components");
    geometry::Matrix3 m(3, 3);
    m(0, 1) = -w[2]; m(0, 2) = w[1];
    m(1, 0) = w[2];  m(1, 2) = -w[0];
    m(2, 0) = -w[1]; m(2, 1) = w[0];
    return m;
}

linalg::Vector vee(const geometry::Matrix3& m) {
    require_3x3(m, "vee");
    // the antisymmetric part, so a matrix that is only nearly skew still gives the nearest ω
    return {(m(2, 1) - m(1, 2)) / 2, (m(0, 2) - m(2, 0)) / 2, (m(1, 0) - m(0, 1)) / 2};
}

SO3Algebra::SO3Algebra()
    : LieAlgebra("so(3)", 0),
      bracket_("SO3Bracket", [](const linalg::Vector& a, const linalg::Vector& b) { return a.cross_product(b); }) {}

std::vector<double> SO3Algebra::coordinates(const linalg::Vector& x) const {
    if (x.size() != 3) throw std::invalid_argument("so(3): an element has 3 components");
    return {x[0], x[1], x[2]};
}

linalg::Vector SO3Algebra::from_coordinates(const std::vector<double>& c) const {
    if (c.size() != 3) throw std::invalid_argument("so(3): needs 3 coordinates");
    return linalg::Vector(c);
}

SO3::SO3(double tolerance)
    : LieGroup("SO(3)", tolerance),
      product_("SO3Product", [](const geometry::Matrix3& a, const geometry::Matrix3& b) { return geometry::compose(a, b); },
               identity3(), false) {}

geometry::Matrix3 SO3::inverse(const geometry::Matrix3& r) const { return geometry::transpose(r); }

geometry::Matrix3 SO3::exp(const linalg::Vector& omega) const {
    const geometry::Matrix3 k = hat(omega);
    const double t = omega.magnitude();
    // R = I + (sin t / t) K + ((1 - cos t) / t²) K². For small t both coefficients lose digits to cancellation,
    // so use their Taylor series there.
    double a, b;
    if (t < 1e-4) {
        a = 1 - t * t / 6;
        b = 0.5 - t * t / 24;
    } else {
        a = std::sin(t) / t;
        b = (1 - std::cos(t)) / (t * t);
    }
    const geometry::Matrix3 k2 = k * k;
    geometry::Matrix3 r = identity3();
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) r(i, j) += a * k(i, j) + b * k2(i, j);
    return r;
}

linalg::Vector SO3::log(const geometry::Matrix3& r) const {
    require_3x3(r, "SO3::log");
    // The rotation's quaternion cos(θ/2) + sin(θ/2) n (with w >= 0) gives θ and n accurately for every angle,
    // where the textbook θ/(2 sin θ) (R - Rᵀ) loses everything near π.
    const Quaternion q = Quaternion::from_matrix(r);
    const double s = std::hypot(q.x(), std::hypot(q.y(), q.z()));
    if (s == 0) return {0, 0, 0};
    const double scale = 2 * std::atan2(s, q.w()) / s;
    return {q.x() * scale, q.y() * scale, q.z() * scale};
}

double SO3::distance(const geometry::Matrix3& a, const geometry::Matrix3& b) const { return geometry::angle_between(a, b); }

linalg::Vector SO3::adjoint(const geometry::Matrix3& r, const linalg::Vector& omega) const { return geometry::apply(r, omega); }

bool SO3::contains(const geometry::Matrix3& r) const {
    if (r.rows() != 3 || r.cols() != 3) return false;
    return geometry::max_difference(geometry::compose(geometry::transpose(r), r), identity3()) <= 1e-9 &&
           std::fabs(geometry::determinant(r) - 1) <= 1e-9;
}

std::vector<geometry::Matrix3> SO3::elements() const {
    std::vector<geometry::Matrix3> out{identity3()};
    for (double t : {PI / 2, PI}) {
        out.push_back(geometry::rotation_x(t));
        out.push_back(geometry::rotation_y(t));
        out.push_back(geometry::rotation_z(t));
    }
    return out;
}

} // namespace abstract_algebra
} // namespace cppmath
