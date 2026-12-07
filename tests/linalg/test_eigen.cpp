#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/linalg/decomposition.hpp"
#include "cppmath/linalg/eigen.hpp"
#include <cmath>
#include <random>

using namespace cppmath::linalg;
using M = Matrix<double>;
using C = std::complex<double>;

namespace {
M random_matrix(std::size_t n, unsigned seed, bool symmetric = false) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> d(-1, 1);
    M a(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) a(i, j) = d(gen);
    return symmetric ? (a + a.transpose()) * 0.5 : a;
}

double trace(const M& a) {
    double t = 0;
    for (std::size_t i = 0; i < a.rows(); ++i) t += a(i, i);
    return t;
}

void check_pair(const M& a, const EigenPair& p, double tol = 1e-9) {
    CHECK(p.vector.magnitude() == doctest::Approx(1));
    CHECK((a * p.vector - p.vector * p.value).magnitude() <= tol * std::max(1.0, std::abs(p.value)));
}

bool close(C a, C b, double tol = 1e-9) { return std::abs(a - b) <= tol * std::max(1.0, std::abs(b)); }
} // namespace

TEST_CASE("power iteration finds the dominant eigenpair") {
    const M a{{2, 1}, {1, 3}};
    const EigenPair p = power_iteration(a);
    CHECK(p.value == doctest::Approx((5 + std::sqrt(5.0)) / 2));
    check_pair(a, p);

    const M negative{{-5, 0, 0}, {0, 1, 0}, {0, 0, 2}};   // largest magnitude, negative sign
    CHECK(power_iteration(negative).value == doctest::Approx(-5));
    CHECK(power_iteration(M(3, 3)).value == 0);           // A x = 0: converges at once

    CHECK_THROWS_AS(power_iteration(M{{0, -1}, {1, 0}}), std::domain_error);   // ±i: no dominant eigenvalue
    CHECK_THROWS_AS(power_iteration(M(2, 3)), std::invalid_argument);
}

TEST_CASE("inverse iteration finds the eigenpair nearest a shift") {
    const M a{{2, 1}, {1, 3}};
    const EigenPair p = inverse_iteration(a, 1.0);
    CHECK(p.value == doctest::Approx((5 - std::sqrt(5.0)) / 2));
    check_pair(a, p);
    const M d{{1, 0, 0}, {0, 2, 0}, {0, 0, 3}};
    CHECK(inverse_iteration(d, 2.0).value == doctest::Approx(2));   // σ is exactly an eigenvalue
    CHECK(inverse_iteration(d, 2.9).value == doctest::Approx(3));
    const M b = random_matrix(8, 3, true);
    for (double shift : {-1.0, 0.0, 1.0}) check_pair(b, inverse_iteration(b, shift));
}

TEST_CASE("eigenvalues: known spectra") {
    SUBCASE("diagonal and triangular") {
        auto e = eigenvalues(M{{3, 0, 0}, {0, -1, 0}, {0, 0, 2}});
        CHECK(close(e[0], 3));
        CHECK(close(e[1], 2));
        CHECK(close(e[2], -1));
        e = eigenvalues(M{{1, 5, 7}, {0, 4, 2}, {0, 0, -3}});
        CHECK(close(e[0], 4));
        CHECK(close(e[1], 1));
        CHECK(close(e[2], -3));
    }
    SUBCASE("a rotation: a conjugate pair") {
        const double c = std::cos(0.3), s = std::sin(0.3);
        const auto e = eigenvalues(M{{c, -s}, {s, c}});
        CHECK(close(e[0], C(c, s)));
        CHECK(close(e[1], C(c, -s)));
    }
    SUBCASE("a companion matrix: the roots of (x - 1)(x - 2)(x - 3) = x³ - 6x² + 11x - 6") {
        const auto e = eigenvalues(M{{6, -11, 6}, {1, 0, 0}, {0, 1, 0}});
        CHECK(close(e[0], 3));
        CHECK(close(e[1], 2));
        CHECK(close(e[2], 1));
    }
    SUBCASE("a cyclic permutation: the 5th roots of unity (needs the exceptional shifts)") {
        M p(5, 5);
        for (std::size_t i = 0; i < 5; ++i) p((i + 1) % 5, i) = 1;
        const auto e = eigenvalues(p);
        REQUIRE(e.size() == 5);
        for (const C& z : e) CHECK(std::abs(std::pow(z, 5) - 1.0) < 1e-9);
        CHECK(close(e[0], 1));
    }
    SUBCASE("a Jordan block: a repeated eigenvalue") {
        const auto e = eigenvalues(M{{2, 1}, {0, 2}});
        CHECK(close(e[0], 2));
        CHECK(close(e[1], 2));
    }
    SUBCASE("a nilpotent Jordan block: 0 eight times, which deflates only slowly") {
        M j(8, 8);
        for (std::size_t i = 0; i + 1 < 8; ++i) j(i, i + 1) = 1;
        j(7, 0) = 1e-30;   // a tiny perturbation: the computed eigenvalues may move by up to (1e-30)^(1/8) ≈ 2e-4
        const auto e = eigenvalues(j);
        REQUIRE(e.size() == 8);
        for (const C& z : e) CHECK(std::abs(z) < 1e-2);
    }
    SUBCASE("1 x 1") { CHECK(close(eigenvalues(M{{-7}})[0], -7)); }
    CHECK_THROWS_AS(eigenvalues(M(2, 3)), std::invalid_argument);
}

TEST_CASE("eigenvalues of random matrices: trace, trace of A², determinant") {
    for (std::size_t n : {3u, 10u, 40u}) {
        const M a = random_matrix(n, 70 + n);
        const auto e = eigenvalues(a);
        REQUIRE(e.size() == n);
        C sum = 0, sum2 = 0, prod = 1;
        for (const C& z : e) sum += z, sum2 += z * z, prod *= z;
        CHECK(std::abs(sum - trace(a)) < 1e-9 * n);
        CHECK(std::abs(sum2 - trace(a * a)) < 1e-9 * n);
        CHECK(std::abs(prod - determinant(a)) < 1e-8 * std::max(1.0, std::abs(determinant(a))));
        // Complex eigenvalues of a real matrix come in conjugate pairs, listed together.
        for (std::size_t k = 0; k < n; ++k)
            if (e[k].imag() > 0) CHECK(close(e[k + 1], std::conj(e[k])));
    }
}

TEST_CASE("symmetric_eigen: A V = V D with V orthogonal") {
    const auto two = symmetric_eigen(M{{2, 1}, {1, 2}});
    CHECK(two.values[0] == doctest::Approx(1));
    CHECK(two.values[1] == doctest::Approx(3));

    for (std::size_t n : {1u, 4u, 12u, 30u}) {
        const M a = random_matrix(n, 200 + n, true);
        const SymmetricEigen s = symmetric_eigen(a);
        M d(n, n);
        for (std::size_t k = 0; k < n; ++k) d(k, k) = s.values[k];
        CHECK(approx_equal(a * s.vectors, s.vectors * d, 1e-12));
        CHECK(approx_equal(s.vectors.transpose() * s.vectors, M::identity(n), 1e-12));
        for (std::size_t k = 1; k < n; ++k) CHECK(s.values[k - 1] <= s.values[k]);
        // agrees with the general QR algorithm
        const auto e = eigenvalues(a);
        for (std::size_t k = 0; k < n; ++k) CHECK(close(e[n - 1 - k], s.values[k], 1e-10));
    }
    CHECK_THROWS_AS(symmetric_eigen(M{{1, 2}, {0, 1}}), std::invalid_argument);
}
