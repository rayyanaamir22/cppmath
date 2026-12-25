/**
 * @file NumericVectorSpace.cpp
 * @brief The example vector space ℝⁿ.
 */
#include "cppmath/abstract_algebra/vector/NumericVectorSpace.hpp"
#include <cmath>
#include <stdexcept>

using namespace cppmath::abstract_algebra::example;

// --- NumericAddition ---
NumericAddition::NumericAddition() : cppmath::abstract_algebra::AlgebraicOperation<NumericVectorElement, NumericVectorSpace>("NumericAddition", 2) {}
NumericVectorElement NumericAddition::operate(const NumericVectorElement& a, const NumericVectorElement& b, const NumericVectorSpace& vs) const {
    if (a.data().size() != b.data().size())
        throw std::invalid_argument("NumericAddition: vectors must have the same length");
    std::vector<double> result(a.data().size());
    for (size_t i = 0; i < result.size(); ++i)
        result[i] = a.data()[i] + b.data()[i];
    return NumericVectorElement(a.parent_structure(), result);
}
bool NumericAddition::is_associative(const NumericVectorSpace&) const { return true; }
bool NumericAddition::is_commutative(const NumericVectorSpace&) const { return true; }
bool NumericAddition::has_identity(const NumericVectorSpace&) const { return true; }
NumericVectorElement NumericAddition::identity(const NumericVectorSpace& vs) const {
    return NumericVectorElement(vs.self(), std::vector<double>(vs.dim(), 0.0));
}

// --- NumericScalarMultiplication ---
NumericScalarMultiplication::NumericScalarMultiplication() : cppmath::abstract_algebra::AlgebraicOperation<NumericVectorElement, NumericVectorSpace>("NumericScalarMultiplication", 2) {}
NumericVectorElement NumericScalarMultiplication::operate(const NumericVectorElement& v, const NumericVectorElement& scalar_as_vector, const NumericVectorSpace& vs) const {
    if (scalar_as_vector.data().empty())
        throw std::invalid_argument("NumericScalarMultiplication: the scalar vector must be non-empty");
    double s = scalar_as_vector.data()[0];
    std::vector<double> result(v.data().size());
    for (size_t i = 0; i < result.size(); ++i)
        result[i] = v.data()[i] * s;
    return NumericVectorElement(v.parent_structure(), result);
}
bool NumericScalarMultiplication::is_associative(const NumericVectorSpace&) const { return true; }
bool NumericScalarMultiplication::is_commutative(const NumericVectorSpace&) const { return false; }

// --- NumericVectorSpace ---
NumericVectorSpace::NumericVectorSpace(size_t dim) : VectorSpace("R^n", 0), add_op_(), scalar_mul_op_(), dim_(dim) {}
const cppmath::abstract_algebra::AlgebraicOperation<NumericVectorElement, NumericVectorSpace>& NumericVectorSpace::addition_op() const { return add_op_; }
const cppmath::abstract_algebra::AlgebraicOperation<NumericVectorElement, NumericVectorSpace>& NumericVectorSpace::scalar_multiplication_op() const { return scalar_mul_op_; }
bool NumericVectorSpace::contains(const NumericVectorElement& element) const {
    return element.data().size() == dim_;
}
std::vector<NumericVectorElement> NumericVectorSpace::elements() const {
    std::vector<NumericVectorElement> elems;
    const auto me = self();
    for (std::size_t i = 0; i < dim_; ++i) {
        std::vector<double> v(dim_, 0.0);
        v[i] = 1.0;
        elems.emplace_back(me, v);
    }
    return elems;
}
std::shared_ptr<const NumericVectorSpace> NumericVectorSpace::self() const {
    try {
        return shared_from_this();
    } catch (const std::bad_weak_ptr&) {   // not owned by a shared_ptr: vectors would have nothing to point to
        throw std::logic_error("NumericVectorSpace: create it with std::make_shared<NumericVectorSpace>(n) to take vectors from it");
    }
}

// --- NumericVectorElement ---
NumericVectorElement::NumericVectorElement(std::shared_ptr<const NumericVectorSpace> parent, const std::vector<double>& data)
    : VectorElement<NumericVectorElement, NumericVectorSpace>(parent), data_(data) {}
const std::vector<double>& NumericVectorElement::data() const { return data_; }
NumericVectorElement NumericVectorElement::add(const NumericVectorElement& other, const NumericVectorSpace& vs) const {
    return vs.addition_op().operate(*this, other, vs);
}
NumericVectorElement NumericVectorElement::scalar_multiply(double scalar, const NumericVectorSpace& vs) const {
    std::vector<double> result(data_.size());
    for (size_t i = 0; i < result.size(); ++i)
        result[i] = data_[i] * scalar;
    return NumericVectorElement(this->parent_structure(), result);
}
bool NumericVectorElement::equals(const NumericVectorElement& other) const {
    if (data_.size() != other.data().size()) return false;
    for (size_t i = 0; i < data_.size(); ++i)
        if (std::abs(data_[i] - other.data()[i]) > 1e-9) return false;
    return true;
} 