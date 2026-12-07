// The dense O(n³) algorithms of linalg at n = 50, 100, 200, 400: factorisations, eigenvalues, matrix functions.
// Scalar code throughout (the compiler auto-vectorises the row updates); a reference for later changes.
#include "cppmath/linalg/decomposition.hpp"
#include "cppmath/linalg/eigen.hpp"
#include "cppmath/linalg/matrix_functions.hpp"
#include "cppmath/utils/benchmark.hpp"
#include <cstdio>
#include <random>

using namespace cppmath::linalg;
using cppmath::utils::do_not_optimize;
using cppmath::utils::measure;

namespace {
Matrix<double> random_matrix(std::size_t n, unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> d(-1, 1);
    Matrix<double> a(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) a(i, j) = d(gen);
    return a;
}
} // namespace

int main() {
    std::printf("median ms (min ms) over the runs\n\n%-22s", "");
    const std::size_t sizes[] = {50, 100, 200, 400};
    for (std::size_t n : sizes) std::printf("%20zu", n);
    std::printf("\n");
    auto row = [&](const char* name, auto&& f) {
        std::printf("%-22s", name);
        for (std::size_t n : sizes) {
            const Matrix<double> a = random_matrix(n, 1);
            const Matrix<double> b = random_matrix(n, 2);
            const Matrix<double> spd = b.transpose() * b + Matrix<double>::identity(n) * static_cast<double>(n);
            const std::size_t runs = n <= 100 ? 15 : n <= 200 ? 7 : 3;
            const auto t = measure([&] { f(a, spd); }, runs);
            char cell[32];
            std::snprintf(cell, sizeof cell, "%.3f (%.3f)", t.median, t.min);
            std::printf("%20s", cell);
        }
        std::printf("\n");
    };
    using M = Matrix<double>;
    row("LU", [](const M& a, const M&) { LUDecomposition lu(a); do_not_optimize(lu); });
    row("QR (Householder)", [](const M& a, const M&) { QRDecomposition qr(a); do_not_optimize(qr); });
    row("Cholesky", [](const M&, const M& s) { CholeskyDecomposition c(s); do_not_optimize(c); });
    row("eigenvalues (QR alg.)", [](const M& a, const M&) { auto e = eigenvalues(a); do_not_optimize(e); });
    row("symmetric_eigen", [](const M&, const M& s) { auto e = symmetric_eigen(s); do_not_optimize(e); });
    row("expm", [](const M& a, const M&) { auto e = expm(a); do_not_optimize(e); });
    return 0;
}
