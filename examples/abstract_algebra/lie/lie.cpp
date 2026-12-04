// lie: the Heisenberg Lie algebra and its Lie group.
// The algebra is the tangent space of the group at the identity; exp carries one to the other.
#include <iostream>
#include "cppmath/abstract_algebra/lie/Heisenberg.hpp"
#include "cppmath/abstract_algebra/lie/LieAlgorithms.hpp"

using namespace cppmath::abstract_algebra;
using namespace cppmath::abstract_algebra::example;

namespace {
std::ostream& operator<<(std::ostream& out, const HeisenbergElement& e) {
    return out << "(" << e.x << ", " << e.y << ", " << e.z << ")";
}
std::ostream& operator<<(std::ostream& out, const HeisenbergGroupElement& g) {
    return out << "[" << g.x << ", " << g.y << ", " << g.z << "]";
}
}

int main() {
    const HeisenbergAlgebra h;
    const HeisenbergElement X{1, 0, 0}, Y{0, 1, 0}, Z{0, 0, 1};

    std::cout << "== The Heisenberg algebra: basis X, Y, Z with [X, Y] = Z ==\n";
    std::cout << "[X, Y] = " << h.bracket(X, Y) << ",  [Y, X] = " << h.bracket(Y, X) << ",  [X, Z] = " << h.bracket(X, Z)
              << "\n";
    const HeisenbergElement a{1, 2, 3}, b{-1, 0.5, 2}, c{0, -2, 1};
    const auto jacobi = h.add(h.add(h.bracket(a, h.bracket(b, c)), h.bracket(b, h.bracket(c, a))), h.bracket(c, h.bracket(a, b)));
    std::cout << "Jacobi identity on a sample: " << jacobi << "\n";
    std::cout << "Axioms hold on the basis and samples: " << std::boolalpha
              << check_lie_axioms(h, {X, Y, Z, a, b, c}) << "\n";

    const HeisenbergGroup group;
    std::cout << "\n== The Heisenberg group: matrices [[1, x, z], [0, 1, y], [0, 0, 1]], written [x, y, z] ==\n";
    const auto gx = group.exp(X), gy = group.exp(Y);
    std::cout << "exp(X) = " << gx << ",  exp(Y) = " << gy << "\n";
    std::cout << "exp(X) exp(Y) = " << group.compose(gx, gy) << ",  exp(Y) exp(X) = " << group.compose(gy, gx)
              << "  (non-abelian)\n";
    std::cout << "Their commutator is exp([X, Y]) = exp(Z) = " << group.exp(Z) << ": the bracket measures non-commutativity.\n";
    std::cout << "exp(X + Y) = " << group.exp(h.add(X, Y)) << ", while exp(X) exp(Y) = exp(X + Y + [X, Y]/2) = "
              << group.exp(h.add(h.add(X, Y), h.scale(0.5, h.bracket(X, Y)))) << "\n";
    std::cout << "log(exp(a)) = " << group.log(group.exp(a)) << " = a\n";
    return 0;
}
