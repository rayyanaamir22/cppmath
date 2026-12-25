/**
 * @file R2VectorSpace.cpp
 * @brief The example vector space ℝ².
 */
#include "cppmath/abstract_algebra/vector/R2VectorSpace.hpp"
#include <memory>
#include <stdexcept>
#include <vector>
#include <cmath>

using namespace cppmath::abstract_algebra::example;

// --- R2Addition ---
R2Addition::R2Addition() : cppmath::abstract_algebra::AlgebraicOperation<R2Vector, R2VectorSpace>("R2Addition", 2) {}
R2Vector R2Addition::operate(const R2Vector& a, const R2Vector& b, const R2VectorSpace& vs) const {
    return R2Vector(a.parent_structure(), a.x() + b.x(), a.y() + b.y());
}
bool R2Addition::is_associative(const R2VectorSpace&) const { return true; }
bool R2Addition::is_commutative(const R2VectorSpace&) const { return true; }
bool R2Addition::has_identity(const R2VectorSpace&) const { return true; }
R2Vector R2Addition::identity(const R2VectorSpace& vs) const {
    return R2Vector(vs.self(), 0.0, 0.0);
}

// --- R2ScalarMultiplication ---
R2ScalarMultiplication::R2ScalarMultiplication() : cppmath::abstract_algebra::AlgebraicOperation<R2Vector, R2VectorSpace>("R2ScalarMultiplication", 2) {}
R2Vector R2ScalarMultiplication::operate(const R2Vector& v, const R2Vector& scalar_as_vector, const R2VectorSpace& vs) const {
    // Use x() of scalar_as_vector as the scalar
    double s = scalar_as_vector.x();
    return R2Vector(v.parent_structure(), v.x() * s, v.y() * s);
}
bool R2ScalarMultiplication::is_associative(const R2VectorSpace&) const { return true; }
bool R2ScalarMultiplication::is_commutative(const R2VectorSpace&) const { return false; }

// --- R2VectorSpace ---
R2VectorSpace::R2VectorSpace() : VectorSpace("R^2", 0), add_op_(), scalar_mul_op_() {}
const cppmath::abstract_algebra::AlgebraicOperation<R2Vector, R2VectorSpace>& R2VectorSpace::addition_op() const { return add_op_; }
const cppmath::abstract_algebra::AlgebraicOperation<R2Vector, R2VectorSpace>& R2VectorSpace::scalar_multiplication_op() const { return scalar_mul_op_; }
bool R2VectorSpace::contains(const R2Vector& element) const {
    // For demo, accept all vectors
    return true;
}
std::vector<R2Vector> R2VectorSpace::elements() const {
    std::vector<R2Vector> elems;
    const auto me = self();
    for (int x = -1; x <= 1; ++x)
        for (int y = -1; y <= 1; ++y) elems.emplace_back(me, x, y);
    return elems;
}
std::shared_ptr<const R2VectorSpace> R2VectorSpace::self() const {
    try {
        return shared_from_this();
    } catch (const std::bad_weak_ptr&) {   // not owned by a shared_ptr: vectors would have nothing to point to
        throw std::logic_error("R2VectorSpace: create it with std::make_shared<R2VectorSpace>() to take vectors from it");
    }
}

// --- R2Vector ---
R2Vector::R2Vector(std::shared_ptr<const R2VectorSpace> parent, double x, double y)
    : AlgebraicElement<R2Vector, R2VectorSpace>(parent), x_(x), y_(y) {}
double R2Vector::x() const { return x_; }
double R2Vector::y() const { return y_; }
R2Vector R2Vector::add(const R2Vector& other, const R2VectorSpace& vs) const {
    return vs.addition_op().operate(*this, other, vs);
}
R2Vector R2Vector::scalar_multiply(double scalar, const R2VectorSpace& vs) const {
    return R2Vector(this->parent_structure(), x_ * scalar, y_ * scalar);
}
bool R2Vector::equals(const R2Vector& other) const {
    return std::abs(x_ - other.x_) < 1e-9 && std::abs(y_ - other.y_) < 1e-9;
}
R2Vector R2Vector::operate(const R2Vector& other, const R2VectorSpace& vs) const {
    return this->add(other, vs);
}

