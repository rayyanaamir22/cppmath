// gimbal_lock_demo: why Euler angles fail at pitch = +-90 degrees, and why quaternions don't.
//
// Euler angles describe an orientation by three turns: yaw about z, pitch about the new y, roll about the newest x.
// That is a coordinate system on the set of rotations, and like latitude and longitude at the North Pole it has a
// singular point. A unit quaternion describes the same orientation as one element of a group, with no coordinates
// that can break down.
#include <cmath>
#include <iomanip>
#include <iostream>
#include "cppmath/abstract_algebra/quaternion/Quaternion.hpp"
#include "cppmath/geometry/rotation.hpp"

using namespace cppmath::geometry;
using cppmath::abstract_algebra::Quaternion;
using cppmath::linalg::Vector;

namespace {
const double PI = 3.14159265358979323846;
double deg(double radians) { return radians * 180 / PI; }
double rad(double degrees) { return degrees * PI / 180; }
// The difference of two angles, wrapped into (-180, 180] degrees.
double angle_change(double from, double to) { return deg(std::remainder(to - from, 2 * PI)); }

void heading(const char* title) { std::cout << "\n== " << title << " ==\n"; }
void show(const char* label, const EulerAngles& e) {
    std::cout << "  " << label << "yaw " << std::setw(8) << deg(e.yaw) << ", pitch " << std::setw(8) << deg(e.pitch)
              << ", roll " << std::setw(8) << deg(e.roll) << "  (degrees)\n";
}
Quaternion quaternion(const EulerAngles& e) {   // three turns, so a product of three unit quaternions
    return Quaternion::from_axis_angle({0, 0, 1}, e.yaw) * Quaternion::from_axis_angle({0, 1, 0}, e.pitch) *
           Quaternion::from_axis_angle({1, 0, 0}, e.roll);
}
}

int main() {
    std::cout << std::fixed << std::setprecision(4);

    heading("1. At pitch = 90 degrees, two dials do the same thing");
    const EulerAngles locked{rad(20), rad(90), rad(10)};
    show("locked:          ", locked);
    const EulerAngles both{rad(20 + 35), rad(90), rad(10 + 35)};
    show("yaw, roll +35:   ", both);
    std::cout << "  largest difference between the two rotation matrices: " << std::scientific << std::setprecision(1)
              << max_difference(rotation_matrix(locked), rotation_matrix(both)) << std::fixed << std::setprecision(4) << "\n"
              << "  Same orientation: only yaw - roll matters, so one of the three degrees of freedom is gone.\n";
    show("euler_angles() of it gives back: ", euler_angles(rotation_matrix(locked)));
    std::cout << "  (it has to choose a split, and picks roll = 0)\n";

    heading("2. The three dials turn about axes that become coplanar");
    std::cout << "  Each angle turns the body about one axis. det of those three axes = -cos(pitch):\n";
    for (double p : {0.0, 45.0, 80.0, 89.0, 89.9, 90.0}) {
        const Matrix3 axes = euler_rate_axes({rad(20), rad(p), rad(10)});
        std::cout << "    pitch " << std::setw(5) << std::setprecision(1) << p << " deg:  det = " << std::setprecision(6)
                  << std::setw(9) << determinant(axes) << std::setprecision(4) << "\n";
    }
    const Matrix3 a = euler_rate_axes(locked);
    std::cout << "  At 90: yaw axis (" << a(0, 0) << ", " << a(1, 0) << ", " << a(2, 0) << "), roll axis (" << a(0, 2)
              << ", " << a(1, 2) << ", " << a(2, 2) << "): the same line.\n";

    heading("3. A small turn the angles can't follow");
    // The turn no dial provides at the lock: about the horizontal direction perpendicular to the pitch axis.
    const EulerAngles near{rad(20), rad(89.9), rad(10)};
    const Vector missing{std::cos(near.yaw), std::sin(near.yaw), 0};
    const double small = rad(0.5);
    const Quaternion nudge = Quaternion::from_axis_angle(missing, small);
    const Matrix3 start = rotation_matrix(near), target = compose(nudge.to_matrix(), start);
    std::cout << "  Start just short of the lock, at pitch 89.9, and turn the body by 0.5 degrees about ("
              << missing[0] << ", " << missing[1] << ", 0).\n";
    const EulerAngles after = euler_angles(target);
    show("before: ", near);
    show("after:  ", after);
    std::cout << "  The Euler angles had to change by yaw " << angle_change(near.yaw, after.yaw) << ", pitch "
              << angle_change(near.pitch, after.pitch) << ", roll " << angle_change(near.roll, after.roll) << " degrees,\n"
              << "  for a turn of " << deg(angle_between(start, target)) << " degrees.\n";
    const Quaternion q0 = quaternion(near), q1 = nudge * q0;
    std::cout << "  The quaternion changed by |q1 - q0| = " << std::setprecision(6) << (q1 - q0).norm()
              << ", which is 2 sin(0.25 deg) = " << 2 * std::sin(small / 4) << std::setprecision(4) << ":\n"
              << "  in proportion to the turn, wherever we are, because a turn is just one multiplication.\n";

    heading("4. Interpolating between two orientations");
    // The second orientation is near the lock, where yaw and roll partly cancel: the angles change a lot
    // more than the orientation does.
    const EulerAngles from{0, rad(30), 0}, to{rad(150), rad(85), rad(150)};
    show("from: ", from);
    show("to:   ", to);
    const int steps = 1000;
    double euler_path = 0, fastest = 0, slowest = 1e9;
    Matrix3 previous = rotation_matrix(from);
    for (int s = 1; s <= steps; ++s) {   // move every angle in a straight line
        const double t = static_cast<double>(s) / steps;
        const Matrix3 m = rotation_matrix({from.yaw + t * (to.yaw - from.yaw), from.pitch + t * (to.pitch - from.pitch),
                                           from.roll + t * (to.roll - from.roll)});
        const double step = angle_between(previous, m);
        euler_path += step;
        fastest = std::max(fastest, step);
        slowest = std::min(slowest, step);
        previous = m;
    }
    const Quaternion qa = quaternion(from), qb = quaternion(to);
    const double direct = (qa.conjugate() * qb).angle();
    std::cout << "  The two orientations are only " << deg(direct) << " degrees apart. Moving the angles in straight lines\n"
              << "  turns the body through " << deg(euler_path) << " degrees on the way, unevenly: the fastest step is "
              << fastest / slowest << " times the slowest.\n";
    double slerp_path = 0;
    fastest = 0;
    slowest = 1e9;
    previous = qa.to_matrix();
    for (int s = 1; s <= steps; ++s) {
        const Matrix3 m = slerp(qa, qb, static_cast<double>(s) / steps).to_matrix();
        const double step = angle_between(previous, m);
        slerp_path += step;
        fastest = std::max(fastest, step);
        slowest = std::min(slowest, step);
        previous = m;
    }
    std::cout << "  slerp of the quaternions turns through " << deg(slerp_path) << " degrees, the direct way, at a steady speed\n"
              << "  (fastest/slowest step " << fastest / slowest << ").\n";

    heading("Why");
    std::cout << "  Rotations form a 3-dimensional group, SO(3). Three angles are coordinates on it, and no way of describing\n"
                 "  every rotation by three numbers avoids a singular point somewhere (Stuelpnagel, 1964), just as longitude\n"
                 "  breaks down at the poles. Unit quaternions use four numbers with one condition, |q| = 1: they cover SO(3)\n"
                 "  twice (q and -q) with no singular point, and composing rotations is just multiplying.\n";
    return 0;
}
