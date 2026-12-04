// rotation: rotations as a Lie group. Angular velocity lives in the Lie algebra so(3), the tangent space at the
// identity; the exponential map turns it into motion. Integrating in the group never meets gimbal lock, while
// integrating Euler angles does.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cppmath/abstract_algebra/lie/LieAlgorithms.hpp"
#include "cppmath/abstract_algebra/lie/Rotation.hpp"
#include "cppmath/abstract_algebra/quaternion/Quaternions.hpp"
#include "cppmath/geometry/rotation.hpp"

using namespace cppmath::abstract_algebra;
using namespace cppmath::geometry;
using cppmath::linalg::Vector;

namespace {
const double PI = 3.14159265358979323846;
double deg(double radians) { return radians * 180 / PI; }
void heading(const char* title) { std::cout << "\n== " << title << " ==\n"; }
std::string vec(const Vector& v) {
    std::ostringstream out;
    out << std::fixed << std::setprecision(4) << "(" << v[0] << ", " << v[1] << ", " << v[2] << ")";
    return out.str();
}

// Euler-angle rates from a body angular velocity: the world angular velocity R ω is J (yaw', pitch', roll'), with J
// the Euler-rate axes, so the rates are J⁻¹ R ω. J⁻¹ has 1/cos(pitch) in it: the rates blow up at the lock.
Vector euler_rates(const EulerAngles& e, const Vector& body_omega) {
    const Matrix3 j = euler_rate_axes(e);
    const Vector world = apply(rotation_matrix(e), body_omega);
    const double det = determinant(j);
    Matrix3 inverse(3, 3);   // the adjugate over the determinant
    for (std::size_t r = 0; r < 3; ++r)
        for (std::size_t c = 0; c < 3; ++c) {
            const std::size_t r1 = (c + 1) % 3, r2 = (c + 2) % 3, c1 = (r + 1) % 3, c2 = (r + 2) % 3;
            inverse(r, c) = (j(r1, c1) * j(r2, c2) - j(r1, c2) * j(r2, c1)) / det;
        }
    return apply(inverse, world);
}
}

int main() {
    std::cout << std::fixed << std::setprecision(4);
    SO3 so3;
    UnitQuaternions su2;

    heading("1. The tangent space: so(3) is angular velocities");
    const Vector w{0.4, -0.9, 1.3};
    std::cout << "  X = " << vec(w) << " in so(3). exp(X) rotates by |X| = " << w.magnitude() << " rad about X.\n";
    const std::function<Matrix3(double)> curve = [&](double t) { return so3.exp(w * t); };
    std::cout << "  The curve t -> exp(tX) has velocity " << vec(body_velocity(so3, curve, 2.0))
              << " at t = 2 (measured from the curve): X again.\n";
    std::cout << "  exp(1.5X) exp(0.5X) is exp(2X)? distance " << std::scientific << std::setprecision(1)
              << so3.distance(so3.compose(so3.exp(w * 1.5), so3.exp(w * 0.5)), so3.exp(w * 2.0)) << std::fixed
              << std::setprecision(4) << ": a one-parameter subgroup.\n";

    heading("2. exp turns + into * only for commuting directions");
    const Vector x{0.6, 0, 0}, y{0, 0.6, 0};
    const auto& g = so3.algebra();
    std::cout << "  X = " << vec(x) << ", Y = " << vec(y) << ", [X, Y] = X x Y = " << vec(g.bracket(x, y)) << "\n";
    std::cout << "  exp(X) exp(Y) vs exp(X + Y):              " << deg(so3.distance(so3.compose(so3.exp(x), so3.exp(y)), so3.exp(x + y)))
              << " degrees apart\n";
    std::cout << "  exp(X) exp(Y) vs exp(X + Y + [X, Y]/2):  "
              << deg(so3.distance(so3.compose(so3.exp(x), so3.exp(y)), so3.exp(g.add(x + y, g.scale(0.5, g.bracket(x, y))))))
              << " degrees apart (the start of the Baker-Campbell-Hausdorff series)\n";

    heading("3. Tumbling through the gimbal lock");
    // A constant body angular velocity, mostly about the body's y-axis: the pitch climbs to within 0.01 degrees of 90.
    const Vector omega{0.003, PI / 2, 0};
    const double duration = 2.0;
    const Matrix3 exact = so3.exp(omega * duration);   // constant ω: the exact answer
    std::cout << "  Body angular velocity " << vec(omega) << " rad/s (turning at " << deg(omega.magnitude())
              << " deg/s) for " << duration << " s, from the identity.\n";
    std::cout << "  steps   Euler angles: error (deg), largest rate (deg/s)   SO(3): error (deg)   SU(2): error (deg)\n";
    for (int steps : {100, 1000, 10000}) {
        const double dt = duration / steps;
        EulerAngles e{0, 0, 0};
        double fastest = 0;
        for (int s = 0; s < steps; ++s) {   // midpoint rule, the same as `integrate` uses
            const Vector k1 = euler_rates(e, omega);
            const EulerAngles middle{e.yaw + k1[0] * dt / 2, e.pitch + k1[1] * dt / 2, e.roll + k1[2] * dt / 2};
            const Vector k2 = euler_rates(middle, omega);
            fastest = std::max({fastest, std::fabs(k2[0]), std::fabs(k2[2])});
            e = {e.yaw + k2[0] * dt, e.pitch + k2[1] * dt, e.roll + k2[2] * dt};
        }
        const std::function<Vector(double)> body = [&](double) { return omega; };
        const std::function<Quaternion(double)> half = [&](double) { return Quaternion::pure(omega) * 0.5; };
        const Matrix3 lie = integrate(so3, so3.identity(), body, 0, duration, static_cast<std::size_t>(steps));
        const Quaternion q = integrate(su2, su2.identity(), half, 0, duration, static_cast<std::size_t>(steps));
        std::cout << "  " << std::setw(5) << steps << "   " << std::setw(12) << deg(angle_between(rotation_matrix(e), exact))
                  << ", " << std::setw(12) << deg(fastest) << "          " << std::scientific << std::setprecision(1)
                  << std::setw(8) << deg(so3.distance(lie, exact)) << "             " << std::setw(8)
                  << deg(so3.distance(q.to_matrix(), exact)) << std::fixed << std::setprecision(4) << "\n";
    }
    std::cout << "  The body turns at 90 deg/s, but near pitch 90 the Euler rates divide by cos(pitch) and reach tens of\n"
                 "  thousands of deg/s, so the angles need far more steps for the same accuracy. The group integrator multiplies\n"
                 "  by exp(omega dt) each step: always a rotation, and here exact, because omega is constant.\n";
    return 0;
}
