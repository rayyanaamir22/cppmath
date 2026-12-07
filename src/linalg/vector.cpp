#include "cppmath/linalg/vector.hpp"
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <string>
#include "cppmath/utils/simd.hpp"

namespace cppmath {
namespace linalg {

// Assignment operator
Vector& Vector::operator=(const Vector& other) {
    if (this != &other) {
        components = other.components;
        dimension = other.dimension;
    }
    return *this;
}

// Access operators
double& Vector::operator[](size_t index) {
    if (index >= dimension) {
        throw std::out_of_range("Vector index out of range");
    }
    return components[index];
}

const double& Vector::operator[](size_t index) const {
    if (index >= dimension) {
        throw std::out_of_range("Vector index out of range");
    }
    return components[index];
}

// Vector operations
Vector Vector::operator+(const Vector& other) const {
    return vector_add(other, false);
}

Vector Vector::operator-(const Vector& other) const {
    return vector_sub(other, false);
}

// The SIMD paths go through utils/simd.hpp: one body per pack and one per element, and the helper supplies the
// loop, the scalar tail, and the per-ISA intrinsics (AVX on x86-64, NEON on arm64).
namespace simd = utils::simd;

namespace {

void require_same_dimension(size_t a, size_t b, const char* what) {
    if (a != b) throw std::invalid_argument(std::string("Vectors must have the same dimension for ") + what);
}
} // namespace

Vector Vector::vector_add(const Vector& other, bool vectorize) const {
    require_same_dimension(dimension, other.dimension, "addition");
    Vector result(dimension);
    const double *a = components.data(), *b = other.components.data();
    double* out = result.components.data();
    simd::for_each_pack(dimension, vectorize, [&](size_t i) { simd::store(out + i, simd::add(simd::load(a + i), simd::load(b + i))); },
                  [&](size_t i) { out[i] = a[i] + b[i]; });
    return result;
}

Vector Vector::vector_sub(const Vector& other, bool vectorize) const {
    require_same_dimension(dimension, other.dimension, "subtraction");
    Vector result(dimension);
    const double *a = components.data(), *b = other.components.data();
    double* out = result.components.data();
    simd::for_each_pack(dimension, vectorize, [&](size_t i) { simd::store(out + i, simd::sub(simd::load(a + i), simd::load(b + i))); },
                  [&](size_t i) { out[i] = a[i] - b[i]; });
    return result;
}

Vector& Vector::add_assign(const Vector& other, bool vectorize) {
    require_same_dimension(dimension, other.dimension, "addition");
    double* a = components.data();
    const double* b = other.components.data();
    simd::for_each_pack(dimension, vectorize, [&](size_t i) { simd::store(a + i, simd::add(simd::load(a + i), simd::load(b + i))); },
                  [&](size_t i) { a[i] += b[i]; });
    return *this;
}

Vector& Vector::sub_assign(const Vector& other, bool vectorize) {
    require_same_dimension(dimension, other.dimension, "subtraction");
    double* a = components.data();
    const double* b = other.components.data();
    simd::for_each_pack(dimension, vectorize, [&](size_t i) { simd::store(a + i, simd::sub(simd::load(a + i), simd::load(b + i))); },
                  [&](size_t i) { a[i] -= b[i]; });
    return *this;
}

Vector Vector::operator*(double scalar) const {
    Vector result(dimension);
    for (size_t i = 0; i < dimension; ++i) {
        result.components[i] = components[i] * scalar;
    }
    return result;
}

Vector Vector::operator/(double scalar) const {
    if (scalar == 0.0) {
        throw std::invalid_argument("Division by zero");
    }
    
    Vector result(dimension);
    for (size_t i = 0; i < dimension; ++i) {
        result.components[i] = components[i] / scalar;
    }
    return result;
}

// Compound assignment operators
Vector& Vector::operator+=(const Vector& other) { return add_assign(other, false); }

Vector& Vector::operator-=(const Vector& other) { return sub_assign(other, false); }

Vector& Vector::operator*=(double scalar) {
    for (size_t i = 0; i < dimension; ++i) {
        components[i] *= scalar;
    }
    return *this;
}

Vector& Vector::operator/=(double scalar) {
    if (scalar == 0.0) {
        throw std::invalid_argument("Division by zero");
    }
    
    for (size_t i = 0; i < dimension; ++i) {
        components[i] /= scalar;
    }
    return *this;
}

// Comparison operators
bool Vector::operator==(const Vector& other) const {
    if (dimension != other.dimension) {
        return false;
    }
    
    for (size_t i = 0; i < dimension; ++i) {
        if (components[i] != other.components[i]) {
            return false;
        }
    }
    return true;
}

bool Vector::operator!=(const Vector& other) const {
    return !(*this == other);
}

// Named equivalents of the operators
Vector Vector::add(const Vector& other) const { return *this + other; }
Vector Vector::scalar_multiply(double scalar) const { return *this * scalar; }

// Additional vector operations
namespace {
// sum(a_i * b_i). The scalar loop is a chain of dependent additions, and the compiler may not reorder floating-point
// additions (that would change the rounding), so it can't vectorise it at -O3 and each add waits for the previous
// one. The SIMD path keeps four independent pack accumulators: 4 · lanes partial sums in flight, which hides the
// latency of the fused multiply-add, and adds them up once at the end. The order of the additions differs, so the
// result can differ from the scalar one in the last bits.
double dot(const double* a, const double* b, size_t n, bool vectorize) {
    size_t i = 0;
    double total = 0.0;
    if (vectorize && simd::enabled) {
        simd::pack acc0 = simd::broadcast(0), acc1 = simd::broadcast(0), acc2 = simd::broadcast(0), acc3 = simd::broadcast(0);
        for (; i + 4 * simd::lanes <= n; i += 4 * simd::lanes) {
            acc0 = simd::fma(simd::load(a + i), simd::load(b + i), acc0);
            acc1 = simd::fma(simd::load(a + i + simd::lanes), simd::load(b + i + simd::lanes), acc1);
            acc2 = simd::fma(simd::load(a + i + 2 * simd::lanes), simd::load(b + i + 2 * simd::lanes), acc2);
            acc3 = simd::fma(simd::load(a + i + 3 * simd::lanes), simd::load(b + i + 3 * simd::lanes), acc3);
        }
        for (; i + simd::lanes <= n; i += simd::lanes) acc0 = simd::fma(simd::load(a + i), simd::load(b + i), acc0);
        total = simd::sum(simd::add(simd::add(acc0, acc1), simd::add(acc2, acc3)));
    }
    for (; i < n; ++i) total += a[i] * b[i];
    return total;
}
} // namespace

double Vector::dot_product(const Vector& other, bool vectorize) const {
    require_same_dimension(dimension, other.dimension, "dot product");
    return dot(components.data(), other.components.data(), dimension, vectorize);
}

Vector Vector::cross_product(const Vector& other) const {
    if (dimension != 3 || other.dimension != 3) {
        throw std::invalid_argument("Cross product is only defined for 3D vectors");
    }
    
    Vector result(3);
    result.components[0] = components[1] * other.components[2] - components[2] * other.components[1];
    result.components[1] = components[2] * other.components[0] - components[0] * other.components[2];
    result.components[2] = components[0] * other.components[1] - components[1] * other.components[0];
    return result;
}

double Vector::magnitude(bool vectorize) const {
    return std::sqrt(dot(components.data(), components.data(), dimension, vectorize));
}

Vector Vector::normalize() const {
    double mag = magnitude();
    if (mag == 0.0) {
        throw std::invalid_argument("Cannot normalize zero vector");
    }
    
    Vector result(dimension);
    for (size_t i = 0; i < dimension; ++i) {
        result.components[i] = components[i] / mag;
    }
    return result;
}

// Utility methods
bool Vector::is_zero() const {
    for (const auto& component : components) {
        if (component != 0.0) {
            return false;
        }
    }
    return true;
}

void Vector::resize(size_t new_dim) {
    components.resize(new_dim, 0.0);
    dimension = new_dim;
}

void Vector::clear() {
    components.clear();
    dimension = 0;
}

// Friend function for scalar multiplication
Vector operator*(double scalar, const Vector& vec) {
    return vec * scalar;
}

} // namespace linalg
} // namespace cppmath
