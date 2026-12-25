#include "cppmath/abstract_algebra/ring/IntegerMod4.hpp"
#include <iostream>
#include <memory>

using namespace cppmath::abstract_algebra::example;

int main() {
    auto ring = std::make_shared<IntegerMod4>();
    auto elems = ring->elements();
    std::cout << "Elements of Z/4Z:" << std::endl;
    for (const auto& e : elems) {
        std::cout << e.residue() << " ";
    }
    std::cout << std::endl;

    auto a = elems[1]; // 1
    auto b = elems[3]; // 3
    std::cout << "\nExample: a = " << a.residue() << ", b = " << b.residue() << std::endl;
    auto sum = a.add(b, *ring);
    auto prod = a.multiply(b, *ring);
    std::cout << "a + b = " << sum.residue() << std::endl;
    std::cout << "a * b = " << prod.residue() << std::endl;
    auto one = IntegerMod4Element(ring, 1);
    std::cout << "Identity: " << one.residue() << std::endl;
    return 0;
} 