// quaternion_demo: Hamilton's quaternions as an algebraic structure.
// A division ring that is not a field: every nonzero element is invertible, but ij != ji.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include "cppmath/abstract_algebra/quaternion/Quaternions.hpp"
#include "cppmath/algebra/roots.hpp"

using namespace cppmath::abstract_algebra;
using cppmath::linalg::Vector;
using Q = Quaternion;

namespace {
const double PI = 3.14159265358979323846;

std::string vec(const Vector& v) {
    std::ostringstream out;
    auto c = [](double x) { return std::fabs(x) < 5e-4 ? 0.0 : x; };   // no "-0.000"
    out << std::fixed << std::setprecision(3) << "(" << c(v[0]) << ", " << c(v[1]) << ", " << c(v[2]) << ")";
    return out.str();
}
// Rounds away the last bits of noise so the printout stays readable.
Q tidy(const Q& q) {
    auto r = [](double x) { return std::fabs(x) < 1e-12 ? 0.0 : std::round(x * 1e6) / 1e6; };
    return {r(q.w()), r(q.x()), r(q.y()), r(q.z())};
}
void heading(const char* title) { std::cout << "\n== " << title << " ==\n"; }
}

int main() {
    const Q one(1), i = Q::i(), j = Q::j(), k = Q::k();

    heading("1. Hamilton's rules: i^2 = j^2 = k^2 = ijk = -1");
    std::cout << "        *   |    1     i     j     k\n";
    const Q units[4] = {one, i, j, k};
    const char* names[4] = {"1", "i", "j", "k"};
    for (int a = 0; a < 4; ++a) {
        std::cout << "        " << names[a] << "   |";
        for (int b = 0; b < 4; ++b) {
            const Q p = units[a] * units[b];
            std::string s = p == one ? "1" : p == -one ? "-1" : p == i ? "i" : p == -i ? "-i" : p == j ? "j" : p == -j ? "-j" : p == k ? "k" : "-k";
            std::cout << std::setw(6) << s;
        }
        std::cout << "\n";
    }
    std::cout << "  ijk = " << (i * j * k).toString() << "\n";

    heading("2. Multiplication is not commutative");
    std::cout << "  ij = " << (i * j).toString() << ",  ji = " << (j * i).toString() << "\n";
    const Q p(1, 2, 3, 4), q(-2, 0.5, 1, -1);
    std::cout << "  p = " << p.toString() << ",  q = " << q.toString() << "\n"
              << "  pq = " << (p * q).toString() << "\n"
              << "  qp = " << (q * p).toString() << "\n"
              << "  pq - qp = " << (p * q - q * p).toString()
              << ": a pure quaternion, twice the cross product of the vector parts " << vec(p.vector().cross_product(q.vector())) << "\n";
    Quaternions h;
    std::cout << "  As a structure: " << h.name() << " has commutative +? " << std::boolalpha
              << h.addition_op().is_commutative(h) << ";  commutative *? " << h.multiplication_op().is_commutative(h) << "\n";

    heading("3. But associative, and a division ring");
    const Q r(0.5, -1, 2, 0);
    std::cout << "  (pq)r = " << tidy((p * q) * r).toString() << "\n  p(qr) = " << tidy(p * (q * r)).toString() << "\n";
    std::cout << "  p^-1 = p* / |p|^2 = " << tidy(p.inverse()).toString() << ",  p p^-1 = " << tidy(p * p.inverse()).toString() << "\n";
    std::cout << "  No p / q: p q^-1 = " << tidy(p * q.inverse()).toString() << " but q^-1 p = " << tidy(q.inverse() * p).toString() << "\n";

    heading("4. The norm is multiplicative: |pq| = |p| |q|");
    std::cout << std::setprecision(15) << "  |p| |q| = " << p.norm() * q.norm() << ",  |pq| = " << (p * q).norm() << "\n";
    std::cout << "  (Squared, this is Euler's four-square identity: a product of two sums of four squares is one too.)\n";
    std::cout << "  The conjugate reverses products: (pq)* = q* p*:  " << std::boolalpha
              << (p * q).conjugate().approx_equal(q.conjugate() * p.conjugate()) << ",  = p* q*?  "
              << (p * q).conjugate().approx_equal(p.conjugate() * q.conjugate()) << "\n";

    heading("5. The centre is R: only reals commute with everything");
    for (const Q& c : {Q(2.5), Q(1, 1, 0, 0), j}) {
        bool central = true;
        for (const Q& u : {i, j, k}) central = central && (c * u == u * c);
        std::cout << "  " << std::setw(22) << std::left << c.toString() << std::right << " commutes with i, j and k: " << central << "\n";
    }

    heading("6. x^2 = -1 has infinitely many solutions");
    std::cout << "  Over the field C, x^2 + 1 has exactly 2 roots (algebra::complex_roots finds "
              << cppmath::algebra::complex_roots(cppmath::algebra::Polynomial<double>{1, 0, 1}).size() << ").\n"
              << "  In H every unit pure quaternion squares to -1. A few at random:\n";
    std::mt19937 rng(7);
    std::normal_distribution<double> normal;
    for (int n = 0; n < 4; ++n) {
        const Q u = Q::pure(Vector{normal(rng), normal(rng), normal(rng)}).normalized();
        std::cout << "    u = " << tidy(u).toString() << ",  u^2 = " << tidy(u * u).toString() << "\n";
    }
    std::cout << "  So the Fundamental Theorem of Algebra (degree n means at most n roots) needs commutativity.\n";

    heading("7. Unit quaternions are a group, and they rotate R^3");
    UnitQuaternions s3;
    std::cout << "  " << s3.name() << ": non-abelian, so is_abelian() = " << s3.is_abelian()
              << ". Its subgroup {+-1, +-i, +-j, +-k} is the quaternion group Q8.\n";
    const Vector x{1, 0, 0}, y{0, 1, 0}, z{0, 0, 1};
    const Q turn_z = Q::from_axis_angle(z, PI / 2), turn_x = Q::from_axis_angle(x, PI / 2);
    std::cout << "  q = cos(45 deg) + sin(45 deg) k turns x = " << vec(x) << " to q x q^-1 = " << vec(turn_z.rotate(x)) << "\n";
    std::cout << "  -q is the same rotation: " << vec((-turn_z).rotate(x)) << "  (two to one onto SO(3))\n";

    heading("8. Non-commutativity is real geometry: the order of turns matters");
    const Vector v{0, 1, 0};
    std::cout << "  v = " << vec(v) << "\n"
              << "  90 deg about x, then about z:  (q_z q_x) v = " << vec((turn_z * turn_x).rotate(v)) << "\n"
              << "  90 deg about z, then about x:  (q_x q_z) v = " << vec((turn_x * turn_z).rotate(v)) << "\n";
    std::cout << "  q_z q_x = " << tidy(turn_z * turn_x).toString() << "\n  q_x q_z = " << tidy(turn_x * turn_z).toString() << "\n";
    return 0;
}
