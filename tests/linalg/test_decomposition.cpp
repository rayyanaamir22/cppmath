#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/linalg/decomposition.hpp"
#include <cmath>
#include <random>

using namespace cppmath::linalg;
using M = Matrix<double>;

namespace {
M random_matrix(std::size_t rows, std::size_t cols, unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> d(-1, 1);
    M a(rows, cols);
    for (std::size_t i = 0; i < rows; ++i)
        for (std::size_t j = 0; j < cols; ++j) a(i, j) = d(gen);
    return a;
}

bool vectors_close(const Vector& a, const Vector& b, double tol = 1e-9) {
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (std::abs(a[i] - b[i]) > tol * std::max(1.0, std::abs(b[i]))) return false;
    return true;
}

bool upper_triangular(const M& a) {
    for (std::size_t i = 0; i < a.rows(); ++i)
        for (std::size_t j = 0; j < std::min(i, a.cols()); ++j)
            if (a(i, j) != 0) return false;
    return true;
}
} // namespace

TEST_CASE("LU: PA = LU, with |multipliers| <= 1") {
    for (std::size_t n : {1u, 2u, 3u, 7u, 20u}) {
        const M a = random_matrix(n, n, 10 + n);
        LUDecomposition lu(a);
        CHECK_FALSE(lu.singular());
        CHECK(approx_equal(lu.permutation_matrix() * a, lu.lower() * lu.upper(), 1e-12));
        CHECK(upper_triangular(lu.upper()));
        const M l = lu.lower();
        for (std::size_t i = 0; i < n; ++i) {
            CHECK(l(i, i) == 1);
            for (std::size_t j = 0; j < i; ++j) CHECK(std::abs(l(i, j)) <= 1);
        }
    }
}

TEST_CASE("LU: solve, determinant and inverse on known answers") {
    const M a{{2, 1, -1}, {-3, -1, 2}, {-2, 1, 2}};
    CHECK(vectors_close(solve(a, Vector{8, -11, -3}), Vector{2, 3, -1}));
    CHECK(determinant(a) == doctest::Approx(-1));
    CHECK(approx_equal(inverse(a) * a, M::identity(3)));
    CHECK(approx_equal(inverse(a), M{{4, 3, -1}, {-2, -2, 1}, {5, 4, -1}}));

    // A zero leading entry needs the row swap; the swap flips the determinant's sign.
    const M swap{{0, 1}, {1, 0}};
    CHECK(determinant(swap) == doctest::Approx(-1));
    CHECK(vectors_close(solve(swap, Vector{3, 5}), Vector{5, 3}));

    CHECK(determinant(M{{3}}) == doctest::Approx(3));
    CHECK(determinant(M::identity(5) * 2.0) == doctest::Approx(32));
}

TEST_CASE("LU: several right-hand sides at once") {
    const M a = random_matrix(6, 6, 3), b = random_matrix(6, 4, 4);
    const M x = LUDecomposition(a).solve(b);
    CHECK(approx_equal(a * x, b, 1e-12));
}

TEST_CASE("LU: a random system recovers its solution") {
    const M a = random_matrix(50, 50, 7);
    Vector x(50);
    for (std::size_t i = 0; i < 50; ++i) x[i] = std::sin(1.0 + i);
    CHECK(vectors_close(solve(a, a * x), x, 1e-9));
}

TEST_CASE("LU: singular matrices") {
    // Exactly singular, and singular only up to rounding (rows in arithmetic progression).
    for (const M& a : {M{{1, 2}, {2, 4}}, M{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}, M(3, 3)}) {
        LUDecomposition lu(a);
        CHECK(lu.singular());
        CHECK(lu.determinant() == 0);
        CHECK_THROWS_AS(lu.solve(Vector(a.rows())), std::domain_error);
        CHECK_THROWS_AS(inverse(a), std::domain_error);
        // The factorisation itself still holds.
        CHECK(approx_equal(lu.permutation_matrix() * a, lu.lower() * lu.upper(), 1e-12));
    }
    // A tiny but regular matrix is not singular: the test is relative to the entries.
    CHECK_FALSE(LUDecomposition(M{{1e-20, 0}, {0, 1e-20}}).singular());
}

TEST_CASE("LU: bad shapes") {
    CHECK_THROWS_AS(LUDecomposition(M(2, 3)), std::invalid_argument);
    CHECK_THROWS_AS((LUDecomposition{M()}), std::invalid_argument);
    CHECK_THROWS_AS((solve(M::identity(2), Vector{1, 2, 3})), std::invalid_argument);
}

TEST_CASE("QR: A = QR with Q orthogonal and R upper triangular") {
    for (auto [m, n] : {std::make_pair(1u, 1u), std::make_pair(3u, 3u), std::make_pair(8u, 3u), std::make_pair(20u, 20u)}) {
        const M a = random_matrix(m, n, 100 + m * n);
        QRDecomposition qr(a);
        CHECK(qr.full_rank());
        const M q = qr.q();
        CHECK(approx_equal(q.transpose() * q, M::identity(m), 1e-12));
        CHECK(upper_triangular(qr.r()));
        CHECK(approx_equal(q * qr.r(), a, 1e-12));
        // apply_qt agrees with multiplying by Qᵀ
        Vector b(m);
        for (std::size_t i = 0; i < m; ++i) b[i] = i + 1.0;
        CHECK(vectors_close(qr.apply_qt(b), q.transpose() * b, 1e-12));
    }
}

TEST_CASE("QR: least squares") {
    SUBCASE("a line through points that lie on it is recovered exactly") {
        // y = 2 + 3x at x = 0..4, fitted with columns (1, x).
        M a(5, 2);
        Vector y(5);
        for (std::size_t i = 0; i < 5; ++i) a(i, 0) = 1, a(i, 1) = i, y[i] = 2 + 3.0 * i;
        CHECK(vectors_close(least_squares(a, y), Vector{2, 3}));
    }
    SUBCASE("the residual is orthogonal to the columns (the normal equations hold)") {
        const M a = random_matrix(12, 4, 9);
        Vector b(12);
        for (std::size_t i = 0; i < 12; ++i) b[i] = std::cos(0.3 * i);
        const Vector x = least_squares(a, b);
        const Vector normal = a.transpose() * (a * x - b);
        for (std::size_t j = 0; j < 4; ++j) CHECK(std::abs(normal[j]) < 1e-12);
    }
    SUBCASE("a classic fit: the mean of the data for the constant model") {
        M ones(4, 1, 1.0);
        CHECK(least_squares(ones, Vector{1, 2, 3, 6})[0] == doctest::Approx(3));
    }
    SUBCASE("square and regular: the same as LU") {
        const M a = random_matrix(5, 5, 21);
        const Vector b{1, -2, 3, 0.5, 4};
        CHECK(vectors_close(least_squares(a, b), solve(a, b), 1e-10));
    }
}

TEST_CASE("QR: rank deficiency and shapes") {
    const M dependent{{1, 2}, {2, 4}, {3, 6}};   // column 2 = 2 * column 1
    QRDecomposition qr(dependent);
    CHECK_FALSE(qr.full_rank());
    CHECK(approx_equal(qr.q() * qr.r(), dependent, 1e-12));
    CHECK_THROWS_AS((qr.least_squares(Vector{1, 2, 3})), std::domain_error);
    CHECK_THROWS_AS(QRDecomposition(M(2, 3)), std::invalid_argument);
    CHECK_THROWS_AS((qr.apply_qt(Vector{1, 2})), std::invalid_argument);
}

TEST_CASE("Cholesky") {
    SUBCASE("a known factor") {
        const M a{{4, 12, -16}, {12, 37, -43}, {-16, -43, 98}};
        CholeskyDecomposition c(a);
        CHECK(approx_equal(c.lower(), M{{2, 0, 0}, {6, 1, 0}, {-8, 5, 3}}));
        CHECK(c.determinant() == doctest::Approx(36));
        CHECK(c.determinant() == doctest::Approx(determinant(a)));
    }
    SUBCASE("AᵀA + I is positive-definite: L Lᵀ = A, and solve agrees with LU") {
        const M b = random_matrix(10, 10, 5);
        const M a = b.transpose() * b + M::identity(10);
        CholeskyDecomposition c(a);
        CHECK(approx_equal(c.lower() * c.lower().transpose(), a, 1e-12));
        const Vector rhs = a * Vector{1, 2, 3, 4, 5, 6, 7, 8, 9, 10};
        CHECK(vectors_close(c.solve(rhs), Vector{1, 2, 3, 4, 5, 6, 7, 8, 9, 10}, 1e-10));
    }
    SUBCASE("not symmetric, not positive-definite") {
        CHECK_THROWS_AS((CholeskyDecomposition(M{{1, 2}, {0, 1}})), std::invalid_argument);
        CHECK_THROWS_AS((CholeskyDecomposition(M{{1, 2}, {2, 1}})), std::domain_error);   // eigenvalues 3, −1
        CHECK_THROWS_AS((CholeskyDecomposition(M{{1, 1}, {1, 1}})), std::domain_error);   // semidefinite
        CHECK_THROWS_AS(CholeskyDecomposition(M(2, 3)), std::invalid_argument);
    }
}
