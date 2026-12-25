/**
 * @file FiniteField.cpp
 * @brief The example field F_p: arithmetic mod a prime p.
 */
#include "cppmath/abstract_algebra/field/FiniteField.hpp"
#include <memory>
#include <vector>
#include <stdexcept>
#include <string>

using namespace cppmath::abstract_algebra;
using namespace cppmath::abstract_algebra::example;

// --- Addition ---
Addition::Addition() : cppmath::abstract_algebra::AlgebraicOperation<FiniteFieldElement, FiniteField>("Addition", 2) {}
FiniteFieldElement Addition::operate(const FiniteFieldElement& a, const FiniteFieldElement& b, const FiniteField& field) const {
    // In long long: for large p the sum or product of two representatives doesn't fit an int.
    int sum = static_cast<int>((static_cast<long long>(a.residue()) + b.residue()) % field.modulus());
    return FiniteFieldElement(a.parent_structure(), sum);
}
bool Addition::is_associative(const FiniteField&) const { return true; }
bool Addition::is_commutative(const FiniteField&) const { return true; }
bool Addition::has_identity(const FiniteField&) const { return true; }
FiniteFieldElement Addition::identity(const FiniteField& field) const {
    return FiniteFieldElement(field.self(), 0);
}

// --- Multiplication ---
Multiplication::Multiplication() : cppmath::abstract_algebra::AlgebraicOperation<FiniteFieldElement, FiniteField>("Multiplication", 2) {}
FiniteFieldElement Multiplication::operate(const FiniteFieldElement& a, const FiniteFieldElement& b, const FiniteField& field) const {
    int prod = static_cast<int>(static_cast<long long>(a.residue()) * b.residue() % field.modulus());
    return FiniteFieldElement(a.parent_structure(), prod);
}
bool Multiplication::is_associative(const FiniteField&) const { return true; }
bool Multiplication::is_commutative(const FiniteField&) const { return true; }
bool Multiplication::has_identity(const FiniteField&) const { return true; }
FiniteFieldElement Multiplication::identity(const FiniteField& field) const {
    return FiniteFieldElement(field.self(), 1);
}

// --- FiniteField ---
namespace {
// Checked before the base class is built, because Field's `order` is initialised from p.
int checked_prime(int p) {
    if (p < 2) throw std::invalid_argument("FiniteField: modulus must be a prime, got " + std::to_string(p));
    for (long long d = 2; d * d <= p; ++d)  // trial division; fine for the small moduli used here
        if (p % d == 0) throw std::invalid_argument("FiniteField: modulus must be a prime, got " + std::to_string(p));
    return p;
}

// Validates the parent, then shifts `value` into 0..p-1 (C++ `%` keeps the sign of the dividend).
int reduce_mod(const std::shared_ptr<const FiniteField>& parent, int value) {
    if (!parent) throw std::invalid_argument("FiniteFieldElement: parent field must not be null");
    int m = parent->modulus();
    value %= m;
    return value < 0 ? value + m : value;   // not (value + m) % m, which overflows for large m
}
} // namespace

FiniteField::FiniteField(int p) : Field("FiniteField", checked_prime(p)), p_(p), add_op_(), mul_op_() {}
int FiniteField::modulus() const { return p_; }
const AlgebraicOperation<FiniteFieldElement, FiniteField>& FiniteField::addition_op() const { return add_op_; }
const AlgebraicOperation<FiniteFieldElement, FiniteField>& FiniteField::multiplication_op() const { return mul_op_; }
bool FiniteField::contains(const FiniteFieldElement& element) const {
    int v = element.residue();
    return v >= 0 && v < p_;
}
std::vector<FiniteFieldElement> FiniteField::elements() const {
    std::vector<FiniteFieldElement> elems;
    const auto me = self();
    for (int i = 0; i < p_; ++i) elems.emplace_back(me, i);
    return elems;
}
FiniteFieldElement FiniteField::element(int value) const { return FiniteFieldElement(self(), value); }
std::shared_ptr<const FiniteField> FiniteField::self() const {
    try {
        return shared_from_this();
    } catch (const std::bad_weak_ptr&) {   // not owned by a shared_ptr: elements would have nothing to point to
        throw std::logic_error("FiniteField: create it with std::make_shared<FiniteField>(p) to take elements from it");
    }
}

// --- FiniteFieldElement ---
FiniteFieldElement::FiniteFieldElement(std::shared_ptr<const FiniteField> parent, int value)
    : FieldElement(parent), residue_(reduce_mod(parent, value)) {}
FiniteFieldElement FiniteFieldElement::add(const FiniteFieldElement& other, const FiniteField& field) const {
    return field.addition_op().operate(*this, other, field);
}
FiniteFieldElement FiniteFieldElement::multiply(const FiniteFieldElement& other, const FiniteField& field) const {
    return field.multiplication_op().operate(*this, other, field);
}
FiniteFieldElement FiniteFieldElement::inverse(const FiniteField& field) const {
    int a = residue_, m = field.modulus();
    int t = 0, newt = 1, r = m, newr = a;
    while (newr != 0) {
        int quotient = r / newr;
        int temp = t;
        t = newt;
        newt = temp - quotient * newt;
        temp = r;
        r = newr;
        newr = temp - quotient * newr;
    }
    if (r > 1) throw std::invalid_argument("FiniteFieldElement: " + std::to_string(a) + " has no inverse mod " + std::to_string(m));
    if (t < 0) t += m;
    return FiniteFieldElement(this->parent_structure(), t);
} 