// LU, QR and Cholesky: solving a system, a determinant and inverse, a least-squares line fit, and an SPD solve.
#include "cppmath/linalg/decomposition.hpp"
#include <cstdio>
#include <iostream>

using namespace cppmath::linalg;
using M = Matrix<double>;

// 6 significant digits for display (toString() prints every digit, so that the text reads back exactly).
static std::string num(double v) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.6g", v + 0.0);   // + 0.0 turns -0 into 0
    return buf;
}
static std::string show(const Vector& v) {
    std::string out = "(";
    for (std::size_t i = 0; i < v.size(); ++i) out += (i ? ", " : "") + num(v[i]);
    return out + ")";
}
static std::string show(const M& m) {
    std::string out = "[";
    for (std::size_t i = 0; i < m.rows(); ++i) {
        out += i ? ", [" : "[";
        for (std::size_t j = 0; j < m.cols(); ++j) out += (j ? ", " : "") + num(m(i, j));
        out += "]";
    }
    return out + "]";
}

int main() {
    std::cout << "== LU with partial pivoting: PA = LU ==\n";
    const M a{{2, 1, -1}, {-3, -1, 2}, {-2, 1, 2}};
    LUDecomposition lu(a);
    std::cout << "A     = " << show(a) << "\n"
              << "L     = " << show(lu.lower()) << "\n"
              << "U     = " << show(lu.upper()) << "\n"
              << "P     = " << show(lu.permutation_matrix()) << "\n"
              << "det A = " << lu.determinant() << "\n"
              << "A^-1  = " << show(lu.inverse()) << "\n"
              << "Ax = (8, -11, -3)  =>  x = " << show(lu.solve(Vector{8, -11, -3})) << "\n";

    const M singular{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}};
    std::cout << "\n" << show(singular) << " is singular: " << std::boolalpha
              << LUDecomposition(singular).singular() << ", det = " << determinant(singular) << "\n";

    std::cout << "\n== QR by Householder reflections: least squares ==\n";
    // Fit y = c0 + c1 x to noisy points near y = 1 + 2x.
    const double xs[] = {0, 1, 2, 3, 4, 5}, ys[] = {1.1, 2.9, 5.2, 6.8, 9.1, 11.0};
    M design(6, 2);
    Vector y(6);
    for (std::size_t i = 0; i < 6; ++i) design(i, 0) = 1, design(i, 1) = xs[i], y[i] = ys[i];
    QRDecomposition qr(design);
    const Vector c = qr.least_squares(y);
    std::printf("best line: y = %.4f + %.4f x   (residual |Ac - y| = %.4f)\n", c[0], c[1], (design * c - y).magnitude());
    std::cout << "R = " << show(qr.r()) << "\n";

    std::cout << "\n== Cholesky: A = L L^T for a symmetric positive-definite A ==\n";
    const M spd{{4, 12, -16}, {12, 37, -43}, {-16, -43, 98}};
    CholeskyDecomposition chol(spd);
    std::cout << "A = " << show(spd) << "\nL = " << show(chol.lower()) << "\ndet A = " << chol.determinant()
              << "\nAx = (1, 2, 3)  =>  x = " << show(chol.solve(Vector{1, 2, 3})) << "\n";
    try {
        CholeskyDecomposition(M{{1, 2}, {2, 1}});
    } catch (const std::domain_error& e) {
        std::cout << "[[1, 2], [2, 1]]: " << e.what() << "\n";
    }
}
