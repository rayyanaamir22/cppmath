// adjoint: how a Lie algebra controls its group. The Baker-Campbell-Hausdorff series, the adjoint representation
// and the Killing form, and the double cover SU(2) -> SO(3).
#include <cmath>
#include <iomanip>
#include <iostream>
#include "cppmath/abstract_algebra/group/GroupAlgorithms.hpp"
#include "cppmath/abstract_algebra/lie/DoubleCover.hpp"
#include "cppmath/abstract_algebra/lie/Heisenberg.hpp"
#include "cppmath/abstract_algebra/lie/LieAlgorithms.hpp"

using namespace cppmath::abstract_algebra;
using namespace cppmath::abstract_algebra::example;
using cppmath::linalg::Matrix;
using cppmath::linalg::Vector;

namespace {
const double PI = 3.14159265358979323846;
// Rounds away the last bits of noise so a quaternion prints readably.
Quaternion tidy(const Quaternion& q) {
    auto r = [](double x) { return std::fabs(x) < 1e-12 ? 0.0 : x; };
    return {r(q.w()), r(q.x()), r(q.y()), r(q.z())};
}
void heading(const char* title) { std::cout << "\n== " << title << " ==\n"; }
void print(const Matrix<double>& m) {
    for (std::size_t i = 0; i < m.rows(); ++i) {
        std::cout << "    [";
        for (std::size_t j = 0; j < m.cols(); ++j) std::cout << std::setw(6) << (std::fabs(m(i, j)) < 1e-12 ? 0.0 : m(i, j));
        std::cout << " ]\n";
    }
}
}

int main() {
    std::cout << std::setprecision(3);
    SO3 so3;
    const auto& g = so3.algebra();

    heading("1. Baker-Campbell-Hausdorff: exp(X) exp(Y) = exp(X + Y + [X, Y]/2 + ...)");
    std::cout << "  log(exp(X) exp(Y)) against the series cut off at each order, in so(3):\n"
              << "     size of X, Y    order 1     order 2     order 3     order 4\n";
    for (double size : {0.4, 0.2, 0.1}) {
        const Vector x = Vector{1, 0.3, -0.5} * size, y = Vector{-0.2, 1, 0.4} * size;
        const Vector z = so3.log(so3.compose(so3.exp(x), so3.exp(y)));
        std::cout << "     " << std::setw(9) << size;
        for (unsigned order = 1; order <= 4; ++order)
            std::cout << std::scientific << std::setw(12) << g.norm(g.subtract(z, bch(g, x, y, order))) << std::defaultfloat;
        std::cout << "\n";
    }
    std::cout << "  Cut off after order n, the error is of size |X|^(n+1): halving X and Y divides it by about 2^(n+1).\n";
    HeisenbergGroup h;
    const HeisenbergElement hx{3, -2, 1}, hy{-1, 4, 2};
    const auto hz = h.log(h.compose(h.exp(hx), h.exp(hy))), series = bch(h.algebra(), hx, hy, 2);
    std::cout << "  In the Heisenberg group (nilpotent) the series stops: for large X = (3, -2, 1), Y = (-1, 4, 2),\n"
              << "  log(exp X exp Y) = (" << hz.x << ", " << hz.y << ", " << hz.z << ") and order 2 gives (" << series.x << ", "
              << series.y << ", " << series.z << ").\n";

    heading("2. The adjoint representation and the Killing form");
    const auto r = so3.exp(Vector{0, 0, PI / 2});
    std::cout << "  Ad_R(w) = R w: an angular velocity seen from a turned frame. For R a quarter turn about z, the matrix of Ad_R:\n";
    print(adjoint_matrix(so3, r));
    std::cout << "  The Killing form B(X, Y) = trace(ad_X ad_Y), as a matrix in each algebra's basis:\n  so(3):\n";
    print(killing_form(g));
    std::cout << "  negative definite, as for every compact group's algebra.\n  su(2):\n";
    print(killing_form(SU2Algebra()));
    std::cout << "  the same algebra, with the bracket twice as large.\n  Heisenberg:\n";
    print(killing_form(HeisenbergAlgebra()));
    std::cout << "  zero: nilpotent algebras are as far from semisimple as can be (Cartan's criterion).\n";

    heading("3. The double cover SU(2) -> SO(3)");
    UnitQuaternions su2;
    std::cout << "  q -> (v -> q v q^-1) is a homomorphism: " << std::boolalpha
              << is_homomorphism(su2, so3, double_cover, su2.elements()) << ". Its kernel among Q8 is {";
    for (const auto& q : kernel(su2, so3, double_cover)) std::cout << " " << q.toString();
    std::cout << " }.\n";
    const Quaternion v = Quaternion::pure(Vector{0.3, -0.2, 0.5});
    const Vector d = differential(su2, so3, double_cover, v);
    std::cout << "  Its differential sends v = " << v.toString() << " to (" << d[0] << ", " << d[1] << ", " << d[2]
              << "): twice v, because exp(v) rotates by 2|v|.\n";
    std::cout << "  A turn by theta about z is the quaternion exp((theta/2) k). Turn steadily and follow the quaternion:\n";
    for (double turns : {1.0, 2.0}) {
        const Quaternion end = su2.exp(Quaternion::pure(Vector{0, 0, PI * turns}));
        std::cout << "    after " << 360 * turns << " deg the rotation is the identity again (distance "
                  << so3.distance(double_cover(end), so3.identity()) << "); the quaternion is " << tidy(end).toString()
                  << "\n";
    }
    std::cout << "  One full turn lifts to a path from 1 to -1, which isn't closed; two turns close it. That is why a loop of\n"
                 "  360-degree rotations can't be shrunk to nothing, but a 720-degree one can (the belt trick).\n";
    return 0;
}
