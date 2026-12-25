#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/core/Rational.hpp"
#include "cppmath/linalg/subspaces.hpp"
#include "cppmath/linalg/svd.hpp"
#include "cppmath/number_theory/big_rational.hpp"
#include <cmath>
#include <random>
#include <stdexcept>

using namespace cppmath::linalg;
using cppmath::number_theory::BigRational;
using Q = Matrix<BigRational>;

namespace {
Q q(std::initializer_list<std::initializer_list<long long>> rows) {
    std::vector<std::vector<long long>> v;
    for (const auto& r : rows) v.emplace_back(r);
    Q out(v.size(), v.front().size());
    for (std::size_t i = 0; i < v.size(); ++i)
        for (std::size_t j = 0; j < v[i].size(); ++j) out(i, j) = BigRational(v[i][j]);
    return out;
}
template <class T>
T dot(const std::vector<T>& a, const std::vector<T>& b) {
    T s(0);
    for (std::size_t i = 0; i < a.size(); ++i) s = s + a[i] * b[i];
    return s;
}
// Every vector of `xs` times A (as A x, so x in ℝⁿ) is zero.
template <class T>
bool annihilated(const Matrix<T>& a, const std::vector<std::vector<T>>& xs) {
    for (const auto& x : xs)
        for (std::size_t i = 0; i < a.rows(); ++i) {
            T s(0);
            for (std::size_t j = 0; j < a.cols(); ++j) s = s + a(i, j) * x[j];
            if (!(s == T(0))) return false;
        }
    return true;
}
double frobenius_distance(const Matrix<double>& a, const Matrix<double>& b) {
    double s = 0;
    for (std::size_t i = 0; i < a.rows(); ++i)
        for (std::size_t j = 0; j < a.cols(); ++j) s += (a(i, j) - b(i, j)) * (a(i, j) - b(i, j));
    return std::sqrt(s);
}
Matrix<double> identity(std::size_t n) {
    Matrix<double> out(n, n, 0.0);
    for (std::size_t k = 0; k < n; ++k) out(k, k) = 1;
    return out;
}
} // namespace

TEST_CASE("row echelon form: pivots and rank, exactly") {
    const auto e = row_echelon(q({{1, 2, 3}, {2, 4, 7}, {3, 6, 10}}));
    CHECK(e.rank() == 2);
    CHECK(e.pivots == std::vector<std::size_t>{0, 2});
    CHECK(e.reduced(0, 1) == BigRational(2));   // x + 2y = 0, z = 0
    CHECK(e.reduced(1, 2) == BigRational(1));
    CHECK(e.reduced(2, 2) == BigRational(0));
}

TEST_CASE("the four subspaces: dimensions (rank-nullity) and orthogonality, exactly") {
    const Q a = q({{1, 2, 3}, {2, 4, 6}});   // rank 1
    const auto s = fundamental_subspaces(a);
    CHECK(s.rank == 1);
    CHECK(s.nullity() == 2);
    CHECK(s.column_space.size() == 1);
    CHECK(s.row_space.size() == 1);
    CHECK(s.null_space.size() == 2);
    CHECK(s.left_null_space.size() == 1);
    CHECK(s.null_space[0] == std::vector<BigRational>{BigRational(-2), BigRational(1), BigRational(0)});
    CHECK(s.left_null_space[0] == std::vector<BigRational>{BigRational(-2), BigRational(1)});
    CHECK(annihilated(a, s.null_space));
    CHECK(annihilated(a.transpose(), s.left_null_space));

    std::mt19937 rng(31);   // random integer matrices of every rank: the theorem's parts 1 and 2
    for (int t = 0; t < 150; ++t) {
        const std::size_t m = 1 + rng() % 5, n = 1 + rng() % 5, r = rng() % (std::min(m, n) + 1);
        Q b(m, r), c(r, n);   // A = B C has rank at most r
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t k = 0; k < r; ++k) b(i, k) = BigRational(static_cast<long long>(rng() % 7) - 3);
        for (std::size_t k = 0; k < r; ++k)
            for (std::size_t j = 0; j < n; ++j) c(k, j) = BigRational(static_cast<long long>(rng() % 7) - 3);
        Q a2(m, n);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < n; ++j) {
                BigRational v(0);
                for (std::size_t k = 0; k < r; ++k) v = v + b(i, k) * c(k, j);
                a2(i, j) = v;
            }
        const auto f = fundamental_subspaces(a2);
        INFO(m << "x" << n << ", rank " << f.rank);
        CHECK(f.rank <= r);
        CHECK(f.column_space.size() == f.rank);
        CHECK(f.row_space.size() == f.rank);                  // dim C(A) = dim C(Aᵀ)
        CHECK(f.null_space.size() == n - f.rank);             // rank-nullity
        CHECK(f.left_null_space.size() == m - f.rank);
        CHECK(annihilated(a2, f.null_space));
        CHECK(annihilated(a2.transpose(), f.left_null_space));
        for (const auto& x : f.null_space)                    // N(A) ⊥ C(Aᵀ)
            for (const auto& row : f.row_space) CHECK(dot(x, row) == BigRational(0));
        for (const auto& y : f.left_null_space)               // N(Aᵀ) ⊥ C(A)
            for (const auto& col : f.column_space) CHECK(dot(y, col) == BigRational(0));
    }
    // core::Rational works too
    Matrix<cppmath::core::Rational> small(2, 2);
    small(0, 0) = 1; small(0, 1) = 2; small(1, 0) = 2; small(1, 1) = 4;
    CHECK(fundamental_subspaces(small).rank == 1);
    CHECK_THROWS_AS(fundamental_subspaces(Q()), std::invalid_argument);
}

TEST_CASE("the SVD: A = U Σ Vᵀ, orthogonal factors, A v_k = σ_k u_k") {
    std::mt19937 rng(7);
    std::normal_distribution<double> g;
    for (int t = 0; t < 60; ++t) {
        const std::size_t m = 1 + rng() % 6, n = 1 + rng() % 6, r = rng() % (std::min(m, n) + 1);
        Matrix<double> b(m, std::max<std::size_t>(r, 1), 0.0), c(std::max<std::size_t>(r, 1), n, 0.0);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t k = 0; k < r; ++k) b(i, k) = g(rng);
        for (std::size_t k = 0; k < r; ++k)
            for (std::size_t j = 0; j < n; ++j) c(k, j) = g(rng);
        const Matrix<double> a = b * c;
        const SVD s = svd(a);
        INFO(m << "x" << n << ", rank " << r);
        CHECK(s.rank() == r);
        CHECK(frobenius_distance(s.u.transpose() * s.u, identity(m)) < 1e-12);
        CHECK(frobenius_distance(s.v.transpose() * s.v, identity(n)) < 1e-12);
        Matrix<double> sigma(m, n, 0.0);
        for (std::size_t k = 0; k < s.sigma.size(); ++k) sigma(k, k) = s.sigma[k];
        CHECK(frobenius_distance(s.u * sigma * s.v.transpose(), a) < 1e-11 * (1 + frobenius_distance(a, Matrix<double>(m, n, 0.0))));
        for (std::size_t k = 1; k < s.sigma.size(); ++k) CHECK(s.sigma[k - 1] >= s.sigma[k]);

        const OrthonormalSubspaces o = orthonormal_subspaces(a);   // part 3: the bases
        CHECK(o.column_space.cols() == r);
        CHECK(o.null_space.cols() == n - r);
        CHECK(o.left_null_space.cols() == m - r);
        if (o.null_space.cols() > 0) CHECK(frobenius_distance(a * o.null_space, Matrix<double>(m, n - r, 0.0)) < 1e-10);
        if (o.left_null_space.cols() > 0)
            CHECK(frobenius_distance(a.transpose() * o.left_null_space, Matrix<double>(n, m - r, 0.0)) < 1e-10);
    }
    // a known case: diag(3, 2) with a zero row
    const SVD s = svd(Matrix<double>{{0, 2}, {3, 0}, {0, 0}});
    CHECK(s.sigma[0] == doctest::Approx(3));
    CHECK(s.sigma[1] == doctest::Approx(2));
    CHECK_THROWS_AS(svd(Matrix<double>()), std::invalid_argument);
}

TEST_CASE("the pseudo-inverse gives the least-squares solution of least norm") {
    const Matrix<double> a{{1, 2}, {2, 4}, {3, 6}};   // rank 1
    const Matrix<double> p = pseudo_inverse(a);
    CHECK(frobenius_distance(a * p * a, a) < 1e-12);   // the Penrose conditions
    CHECK(frobenius_distance(p * a * p, p) < 1e-12);
    const Matrix<double> inv = pseudo_inverse(Matrix<double>{{2, 1}, {1, 3}});   // invertible: the inverse
    CHECK(inv(0, 0) == doctest::Approx(0.6));
    CHECK(inv(0, 1) == doctest::Approx(-0.2));
}
