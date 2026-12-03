#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <cmath>
#include <random>
#include <stdexcept>
#include "cppmath/abstract_algebra/quaternion/Quaternions.hpp"
#include "cppmath/geometry/rotation.hpp"

using namespace cppmath::abstract_algebra;
namespace geometry = cppmath::geometry;
using cppmath::linalg::Vector;
using Q = Quaternion;

namespace {
const double PI = 3.14159265358979323846;

Q random_q(std::mt19937& rng) {
    std::uniform_real_distribution<double> u(-2, 2);
    return {u(rng), u(rng), u(rng), u(rng)};
}
Vector random_v(std::mt19937& rng) {
    std::uniform_real_distribution<double> u(-2, 2);
    return {u(rng), u(rng), u(rng)};
}
bool close(const Vector& a, const Vector& b, double eps = 1e-12) {
    for (std::size_t i = 0; i < 3; ++i)
        if (std::fabs(a[i] - b[i]) > eps) return false;
    return true;
}
}

TEST_CASE("Hamilton's rules") {
    const Q i = Q::i(), j = Q::j(), k = Q::k(), minus_one(-1);
    CHECK(i * i == minus_one);
    CHECK(j * j == minus_one);
    CHECK(k * k == minus_one);
    CHECK(i * j * k == minus_one);
    CHECK(i * j == k);
    CHECK(j * k == i);
    CHECK(k * i == j);
    CHECK(j * i == -k);   // not commutative
    CHECK(k * j == -i);
    CHECK(i * k == -j);
}

TEST_CASE("division ring axioms on random quaternions") {
    std::mt19937 rng(1);
    for (int n = 0; n < 500; ++n) {
        const Q p = random_q(rng), q = random_q(rng), r = random_q(rng);
        CHECK(((p * q) * r).approx_equal(p * (q * r), 1e-12));
        CHECK((p * (q + r)).approx_equal(p * q + p * r, 1e-12));
        CHECK(((q + r) * p).approx_equal(q * p + r * p, 1e-12));
        CHECK((p * p.inverse()).approx_equal(Q(1), 1e-12));
        CHECK((p.inverse() * p).approx_equal(Q(1), 1e-12));
        CHECK(std::fabs((p * q).norm() - p.norm() * q.norm()) <= 1e-12 * p.norm() * q.norm());
        CHECK((p * q).conjugate().approx_equal(q.conjugate() * p.conjugate(), 1e-12));   // reverses the order
        CHECK((p * p.conjugate()).approx_equal(Q(p.norm_squared()), 1e-12));
        // pq - qp is twice the cross product of the vector parts
        const Vector cross = p.vector().cross_product(q.vector());
        CHECK((p * q - q * p).approx_equal(Q::pure(cross) * 2.0, 1e-12));
        CHECK((2.5 * p).approx_equal(p * 2.5, 0));
        CHECK((p * Q(2.5)).approx_equal(Q(2.5) * p, 0));                                 // reals are central
    }
}

TEST_CASE("rotations agree with rotation matrices") {
    const Vector x{1, 0, 0}, y{0, 1, 0}, z{0, 0, 1};
    CHECK(close(Q::from_axis_angle(z, PI / 2).rotate(x), y));
    CHECK(close(Q::from_axis_angle(x, PI / 2).rotate(y), z));
    CHECK(close(Q::from_axis_angle(y, PI / 2).rotate(z), x));

    std::mt19937 rng(2);
    std::uniform_real_distribution<double> angle(-PI, PI);
    for (int n = 0; n < 300; ++n) {
        const double a = angle(rng);
        const Vector v = random_v(rng);
        CHECK(close(Q::from_axis_angle(x, a).rotate(v), geometry::apply(geometry::rotation_x(a), v)));
        CHECK(close(Q::from_axis_angle(y, a).rotate(v), geometry::apply(geometry::rotation_y(a), v)));
        CHECK(close(Q::from_axis_angle(z, a).rotate(v), geometry::apply(geometry::rotation_z(a), v)));

        const Q p = random_q(rng), q = random_q(rng);
        CHECK(close(p.rotate(v), geometry::apply(p.to_matrix(), v)));
        CHECK(close((p * q).rotate(v), p.rotate(q.rotate(v))));                         // a product does q first
        CHECK(close((-p).rotate(v), p.rotate(v)));                                       // double cover
        CHECK(std::fabs(p.rotate(v).magnitude() - v.magnitude()) <= 1e-12);
        CHECK(geometry::determinant(p.to_matrix()) == doctest::Approx(1.0));

        const Q u = p.normalized();
        CHECK(Q::from_matrix(u.to_matrix()).approx_equal(u.w() < 0 ? -u : u, 1e-12));
        CHECK(Q::from_axis_angle(u.axis(), u.angle()).approx_equal(u.w() < 0 ? -u : u, 1e-12));

        // Euler angles are three rotations about axes, so their quaternion is the product of three
        const geometry::EulerAngles e{angle(rng), angle(rng) / 2, angle(rng)};
        const Q from_euler = Q::from_axis_angle(z, e.yaw) * Q::from_axis_angle(y, e.pitch) * Q::from_axis_angle(x, e.roll);
        CHECK(geometry::max_difference(from_euler.to_matrix(), geometry::rotation_matrix(e)) <= 1e-12);
    }
    // half turns, where the trace of the matrix is -1 and the naive formula divides by zero
    for (const Vector& a : {x, y, z, Vector{1, 1, 0}, Vector{1, -2, 3}}) {
        const Q half = Q::from_axis_angle(a, PI);
        CHECK(Q::from_matrix(half.to_matrix()).approx_equal(half.w() < 0 ? -half : half, 1e-12));
        CHECK(half.angle() == doctest::Approx(PI));
    }
}

TEST_CASE("angle, axis, slerp") {
    const Vector z{0, 0, 2};
    const Q q = Q::from_axis_angle(z, 1.2);
    CHECK(q.angle() == doctest::Approx(1.2));
    CHECK(close(q.axis(), Vector{0, 0, 1}));
    CHECK((-q).angle() == doctest::Approx(1.2));
    CHECK(close((-q).axis(), Vector{0, 0, 1}));
    CHECK(Q::from_axis_angle(z, -1.2).angle() == doctest::Approx(1.2));
    CHECK(close(Q::from_axis_angle(z, -1.2).axis(), Vector{0, 0, -1}));
    CHECK(Q(3).angle() == 0);
    CHECK_THROWS_AS(Q(3).axis(), std::invalid_argument);

    std::mt19937 rng(3);
    for (int n = 0; n < 100; ++n) {
        const Q a = random_q(rng).normalized(), b = random_q(rng).normalized();
        CHECK(slerp(a, b, 0).approx_equal(a, 1e-12));
        const Q end = slerp(a, b, 1);
        CHECK((end.approx_equal(b, 1e-12) || end.approx_equal(-b, 1e-12)));
        // constant angular speed along the way
        const double total = (a.conjugate() * end).angle();
        for (double t : {0.1, 0.25, 0.5, 0.9}) {
            const Q m = slerp(a, b, t);
            CHECK(std::fabs(m.norm() - 1) <= 1e-12);
            CHECK((a.conjugate() * m).angle() == doctest::Approx(t * total).epsilon(1e-9));
        }
        CHECK(total <= PI + 1e-12);                                                       // the short way round
    }
    CHECK(slerp(Q(1), Q(1), 0.3).approx_equal(Q(1), 1e-15));
}

TEST_CASE("errors and text") {
    CHECK_THROWS_AS(Q(0).inverse(), std::invalid_argument);
    CHECK_THROWS_AS(Q(0).normalized(), std::invalid_argument);
    CHECK_THROWS_AS(Q(0).rotate(Vector{1, 0, 0}), std::invalid_argument);
    CHECK_THROWS_AS(Q(0).to_matrix(), std::invalid_argument);
    CHECK_THROWS_AS(Q(0).angle(), std::invalid_argument);
    CHECK_THROWS_AS(Q(1) / 0.0, std::invalid_argument);
    CHECK_THROWS_AS(Q::pure(Vector{1, 2}), std::invalid_argument);
    CHECK_THROWS_AS(Q::from_axis_angle(Vector{0, 0, 0}, 1), std::invalid_argument);
    CHECK_THROWS_AS(Q(1).rotate(Vector{1, 2, 3, 4}), std::invalid_argument);
    CHECK_THROWS_AS(Q::from_matrix(cppmath::linalg::Matrix<double>(2, 2)), std::invalid_argument);
    CHECK_THROWS_AS(slerp(Q(0), Q(1), 0.5), std::invalid_argument);
    CHECK(Q(1, 2, -3, 0.5).toString() == "(1 + 2i - 3j + 0.5k)");
    CHECK(Q().toString() == "(0 + 0i + 0j + 0k)");
}

TEST_CASE("the structures") {
    Quaternions h;
    CHECK(h.addition_op().is_commutative(h));
    CHECK_FALSE(h.multiplication_op().is_commutative(h));
    CHECK(h.multiplication_op().is_associative(h));
    CHECK(h.identity() == Q(0));
    CHECK(h.one() == Q(1));
    CHECK(h.multiplication_op().operate(Q::i(), Q::j(), h) == Q::k());
    CHECK(h.inverse(Q(0, 2, 0, 0)).approx_equal(Q(0, -0.5, 0, 0), 0));
    CHECK(h.contains(Q(1, 2, 3, 4)));
    CHECK_FALSE(h.contains(Q(std::nan(""), 0, 0, 0)));
    CHECK(h.order() == 0);

    UnitQuaternions g;
    CHECK_FALSE(g.is_abelian());
    CHECK(g.identity() == Q(1));
    const auto q8 = g.elements();
    REQUIRE(q8.size() == 8);
    for (const Q& a : q8) {                                                                  // Q₈ is closed
        CHECK(g.contains(a));
        CHECK(g.operation().operate(a, g.inverse(a), g) == Q(1));
        for (const Q& b : q8) {
            bool found = false;
            for (const Q& c : q8) found = found || c == a * b;
            CHECK(found);
        }
    }
    CHECK(g.contains(Q(1, 1, 1, 1).normalized()));
    CHECK_FALSE(g.contains(Q(1, 1, 1, 1)));
    CHECK_THROWS_AS(UnitQuaternions(-1), std::invalid_argument);
}
