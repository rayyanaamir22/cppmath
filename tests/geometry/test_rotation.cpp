#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <cmath>
#include <random>
#include <stdexcept>
#include "cppmath/geometry/rotation.hpp"

using namespace cppmath::geometry;
using cppmath::linalg::Vector;

namespace {
const double PI = 3.14159265358979323846;
Matrix3 identity() {
    Matrix3 m(3, 3);
    for (std::size_t i = 0; i < 3; ++i) m(i, i) = 1;
    return m;
}
}

TEST_CASE("rotation matrices") {
    const Vector v = apply(rotation_z(PI / 2), Vector{1, 0, 0});
    CHECK(v[0] == doctest::Approx(0).epsilon(1e-15));
    CHECK(v[1] == doctest::Approx(1));
    std::mt19937 rng(1);
    std::uniform_real_distribution<double> u(-PI, PI);
    for (int n = 0; n < 200; ++n) {
        const EulerAngles e{u(rng), u(rng) / 2, u(rng)};
        const Matrix3 r = rotation_matrix(e);
        CHECK(max_difference(compose(transpose(r), r), identity()) <= 1e-14);
        CHECK(determinant(r) == doctest::Approx(1.0));
        CHECK(angle_between(r, r) <= 1e-7);
        const double a = std::fabs(u(rng));
        CHECK(angle_between(r, compose(r, rotation_x(a))) == doctest::Approx(a));
        CHECK(angle_between(r, compose(rotation_y(a), r)) == doctest::Approx(a));
    }
    CHECK(angle_between(identity(), rotation_z(PI)) == doctest::Approx(PI));
}

TEST_CASE("Euler angles round trip away from gimbal lock") {
    std::mt19937 rng(2);
    std::uniform_real_distribution<double> u(-PI, PI);
    for (int n = 0; n < 500; ++n) {
        const EulerAngles e{u(rng), u(rng) * 0.49, u(rng)};
        const EulerAngles back = euler_angles(rotation_matrix(e));
        CHECK(back.yaw == doctest::Approx(e.yaw));
        CHECK(back.pitch == doctest::Approx(e.pitch));
        CHECK(back.roll == doctest::Approx(e.roll));
        CHECK(determinant(euler_rate_axes(e)) == doctest::Approx(-std::cos(e.pitch)));
    }
}

TEST_CASE("gimbal lock") {
    for (double pitch : {PI / 2, -PI / 2}) {
        // only yaw - roll (pitch +90°) or yaw + roll (pitch -90°) matters
        const double sign = pitch > 0 ? 1 : -1;
        const Matrix3 a = rotation_matrix({0.3, pitch, 0.5});
        const Matrix3 b = rotation_matrix({0.3 + 0.7, pitch, 0.5 + sign * 0.7});
        CHECK(max_difference(a, b) <= 1e-15);
        // decomposition picks roll = 0 and still gives the same matrix
        const EulerAngles e = euler_angles(a);
        CHECK(e.roll == 0);
        CHECK(e.pitch == doctest::Approx(pitch));
        CHECK(max_difference(rotation_matrix(e), a) <= 1e-15);
        // the yaw and roll axes coincide, so the rate axes span only a plane
        const Matrix3 j = euler_rate_axes({0.3, pitch, 0.5});
        CHECK(std::fabs(determinant(j)) <= 1e-15);
        for (std::size_t i = 0; i < 3; ++i) CHECK(std::fabs(j(i, 0) * sign - j(i, 2) * -1) <= 1e-15);
    }
}

TEST_CASE("errors") {
    CHECK_THROWS_AS(euler_angles(Matrix3(2, 3)), std::invalid_argument);
    CHECK_THROWS_AS(apply(identity(), Vector{1, 2}), std::invalid_argument);
    CHECK_THROWS_AS(transpose(Matrix3(2, 2)), std::invalid_argument);
    CHECK_THROWS_AS(compose(identity(), Matrix3(3, 2)), std::invalid_argument);
    CHECK_THROWS_AS(determinant(Matrix3(1, 1)), std::invalid_argument);
    CHECK_THROWS_AS(angle_between(identity(), Matrix3(2, 2)), std::invalid_argument);
    CHECK_THROWS_AS(max_difference(identity(), Matrix3(2, 2)), std::invalid_argument);
}
