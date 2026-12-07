#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/linalg/decomposition.hpp"
#include "cppmath/linalg/matrix_functions.hpp"
#include <cmath>
#include <random>

using namespace cppmath::linalg;
using M = Matrix<double>;

namespace {
M random_matrix(std::size_t n, unsigned seed, double scale) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> d(-scale, scale);
    M a(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) a(i, j) = d(gen);
    return a;
}
M rotation(double theta) { return M{{std::cos(theta), -std::sin(theta)}, {std::sin(theta), std::cos(theta)}}; }
// The skew-symmetric matrix ŵ with ŵ v = w × v.
M hat(double x, double y, double z) { return M{{0, -z, y}, {z, 0, -x}, {-y, x, 0}}; }
} // namespace

TEST_CASE("expm: closed forms") {
    CHECK(approx_equal(expm(M(3, 3)), M::identity(3)));
    CHECK(approx_equal(expm(M{{1, 0}, {0, -2}}), M{{std::exp(1.0), 0}, {0, std::exp(-2.0)}}, 1e-14));
    // Nilpotent: the series stops. N³ = 0, so exp(N) = I + N + N²/2.
    const M n{{0, 1, 2}, {0, 0, 3}, {0, 0, 0}};
    CHECK(approx_equal(expm(n), M::identity(3) + n + n * n * 0.5, 1e-14));
    CHECK(approx_equal(expm(M{{0, 1}, {0, 0}}), M{{1, 1}, {0, 1}}));   // not entrywise
    // A large norm, so the scaling and squaring does real work: a rotation by 20 radians.
    CHECK(approx_equal(expm(M{{0, -20}, {20, 0}}), rotation(20), 1e-12));
    CHECK(approx_equal(expm(M{{30}}), M{{std::exp(30.0)}}, 1e-13));
}

TEST_CASE("expm of a skew-symmetric matrix is a rotation (Rodrigues' formula)") {
    const double x = 0.3, y = -1.2, z = 0.8, theta = std::sqrt(x * x + y * y + z * z);
    const M k = hat(x / theta, y / theta, z / theta);
    const M r = expm(hat(x, y, z));
    CHECK(approx_equal(r, M::identity(3) + k * std::sin(theta) + k * k * (1 - std::cos(theta)), 1e-14));
    CHECK(approx_equal(r.transpose() * r, M::identity(3), 1e-14));
    CHECK(determinant(r) == doctest::Approx(1));
}

TEST_CASE("expm: exp(A) exp(-A) = I, and exp(A + B) = exp(A) exp(B) when AB = BA") {
    for (unsigned seed : {1u, 2u, 3u}) {
        const M a = random_matrix(6, seed, 1.5);
        CHECK(approx_equal(expm(a) * expm(-a), M::identity(6), 1e-12));
        CHECK(approx_equal(expm(a * 2.0), expm(a) * expm(a), 1e-12));
    }
}

TEST_CASE("sqrtm") {
    CHECK(approx_equal(sqrtm(M{{4, 0}, {0, 9}}), M{{2, 0}, {0, 3}}));
    CHECK(approx_equal(sqrtm(rotation(1.0)), rotation(0.5), 1e-12));
    const M b = random_matrix(5, 4, 1);
    const M spd = b.transpose() * b + M::identity(5);
    const M root = sqrtm(spd);
    CHECK(approx_equal(root * root, spd, 1e-12));
    CHECK(approx_equal(root, root.transpose(), 1e-12));   // the root of an SPD matrix is SPD
    CHECK_THROWS_AS(sqrtm(M{{-1, 0}, {0, 1}}), std::domain_error);
    CHECK_THROWS_AS(sqrtm(M(2, 3)), std::invalid_argument);
}

TEST_CASE("logm") {
    CHECK(approx_equal(logm(M::identity(4)), M(4, 4)));
    CHECK(approx_equal(logm(M{{std::exp(1.0), 0}, {0, std::exp(2.0)}}), M{{1, 0}, {0, 2}}, 1e-13));
    CHECK(approx_equal(logm(rotation(0.5)), M{{0, -0.5}, {0.5, 0}}, 1e-13));   // back to the Lie algebra so(2)
    CHECK(approx_equal(logm(M{{1, 1}, {0, 1}}), M{{0, 1}, {0, 0}}, 1e-13));    // a Jordan block
    CHECK(approx_equal(logm(M{{1e4, 0}, {0, 1e-4}}), M{{std::log(1e4), 0}, {0, std::log(1e-4)}}, 1e-12));
    for (unsigned seed : {5u, 6u, 7u}) {
        // Eigenvalues of A with |Im| < π, so log(exp(A)) is A itself.
        const M a = random_matrix(5, seed, 0.5);
        CHECK(approx_equal(logm(expm(a)), a, 1e-11));
        const M b = random_matrix(5, seed + 10, 1);
        const M spd = b.transpose() * b + M::identity(5);
        CHECK(approx_equal(expm(logm(spd)), spd, 1e-11));
    }
    CHECK_THROWS_AS(logm(M{{-1, 0}, {0, 1}}), std::domain_error);   // a negative eigenvalue
    CHECK_THROWS_AS(logm(M{{1, 2}, {2, 4}}), std::domain_error);    // singular: eigenvalue 0
    CHECK_THROWS_AS(logm(rotation(std::acos(-1.0))), std::domain_error);   // −I: rotation by π
}
