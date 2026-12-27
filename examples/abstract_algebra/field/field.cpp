#include "cppmath/abstract_algebra/field/FiniteField.hpp"
#include "cppmath/abstract_algebra/field/GaloisField.hpp"
#include "cppmath/abstract_algebra/field/NumberField.hpp"
#include "cppmath/algebra/expression.hpp"
#include "cppmath/core/Printer.hpp"
#include <iostream>
#include <memory>

using namespace cppmath::abstract_algebra::example;

int main() {
    // Create a finite field of order 7 (mod 7)
    auto field = std::make_shared<FiniteField>(7);
    FiniteFieldElement a(field, 3);
    FiniteFieldElement b(field, 5);

    auto sum = a.add(b, *field);
    auto prod = a.multiply(b, *field);
    auto inv = a.inverse(*field);

    std::cout << "a = " << a.residue() << std::endl;
    std::cout << "b = " << b.residue() << std::endl;
    std::cout << "a + b = " << sum.residue() << std::endl;
    std::cout << "a * b = " << prod.residue() << std::endl;
    std::cout << "a^-1 = " << inv.residue() << std::endl;

    // Field extensions: Q(sqrt 2), and the finite field GF(8)
    using cppmath::abstract_algebra::GaloisField;
    using cppmath::abstract_algebra::NumberField;
    using cppmath::number_theory::BigRational;
    const NumberField k = NumberField::quadratic(2);
    const auto x = k.element(cppmath::algebra::RationalPolynomial({BigRational(1), BigRational(1)}));   // 1 + a, a = sqrt 2
    std::cout << "\nIn Q(sqrt 2), with a = sqrt 2: 1/(1 + a) = " << k.toString(k.inverse(x))
              << ", N(1 + a) = " << k.norm(x).toString() << ", and its minimal polynomial is "
              << cppmath::core::pretty(*cppmath::algebra::to_expression(k.minimal_polynomial(x), "x")) << "." << std::endl;
    const GaloisField f8(2, 3);
    std::cout << f8.name() << " has " << f8.size() << " elements; " << f8.toString(f8.primitive_element())
              << " generates its multiplicative group, and Frobenius (a -> a^2) generates its Galois group, of order "
              << f8.galois_group().order() << "." << std::endl;
    return 0;
} 