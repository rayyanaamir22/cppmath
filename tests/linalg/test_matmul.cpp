#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "cppmath/linalg/matmul.hpp"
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
} // namespace

TEST_CASE("every algorithm and thread count agrees with the naive product") {
    // Shapes chosen to hit every edge: below one micro-tile, ragged rows and columns, and across the 64 / 128 / 256
    // block boundaries.
    const std::size_t shapes[][3] = {{1, 1, 1}, {3, 5, 2}, {4, 8, 8}, {7, 3, 9}, {37, 41, 29}, {130, 260, 270}, {66, 129, 257}};
    for (const auto& s : shapes) {
        const M a = random_matrix(s[0], s[1], 1 + s[0]), b = random_matrix(s[1], s[2], 2 + s[2]);
        const M reference = a * b;
        for (auto algorithm : {MatmulAlgorithm::Naive, MatmulAlgorithm::Reordered, MatmulAlgorithm::Blocked, MatmulAlgorithm::Simd})
            for (unsigned threads : {1u, 2u, 3u, 0u}) {
                INFO("shape " << s[0] << "x" << s[1] << " * " << s[1] << "x" << s[2] << ", algorithm "
                              << static_cast<int>(algorithm) << ", threads " << threads);
                CHECK(approx_equal(multiply(a, b, algorithm, threads), reference, 1e-13));
            }
    }
}

TEST_CASE("multiply: exact small cases, empty shapes and errors") {
    CHECK(multiply(M{{1, 2}, {3, 4}}, M{{5, 6}, {7, 8}}) == M{{19, 22}, {43, 50}});
    CHECK(multiply(M::identity(9), random_matrix(9, 9, 5)) == random_matrix(9, 9, 5));
    CHECK(multiply(M(3, 0), M(0, 4)) == M(3, 4));   // the empty sum is 0
    CHECK(multiply(M(0, 3), M(3, 2)).rows() == 0);
    CHECK_THROWS_AS(multiply(M(2, 3), M(2, 3)), std::invalid_argument);
}
