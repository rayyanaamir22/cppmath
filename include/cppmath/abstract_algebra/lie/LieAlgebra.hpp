#pragma once
#include "cppmath/abstract_algebra/AlgebraicOperation.hpp"
#include "cppmath/abstract_algebra/AlgebraicStructure.hpp"
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace cppmath {
namespace abstract_algebra {

/**
 * @brief A bracket given by a function: bilinear, antisymmetric, neither associative nor commutative, and with no
 *        identity element.
 *
 * Saves each Lie algebra from writing its own AlgebraicOperation subclass.
 */
template <class Element, class Structure>
class LieBracket : public AlgebraicOperation<Element, Structure> {
public:
    /** @param name the operation's name. @param bracket [x, y]. */
    LieBracket(std::string name, std::function<Element(const Element&, const Element&)> bracket)
        : AlgebraicOperation<Element, Structure>(std::move(name), 2), bracket_(std::move(bracket)) {}
    /** @brief [a, b]. */
    Element operate(const Element& a, const Element& b, const Structure&) const override { return bracket_(a, b); }
    bool is_associative(const Structure&) const override { return false; }
    bool is_commutative(const Structure&) const override { return false; }

private:
    std::function<Element(const Element&, const Element&)> bracket_;
};

/**
 * @brief A finite-dimensional real Lie algebra: a vector space with a bracket [x, y] that is bilinear, antisymmetric
 *        ([x, x] = 0) and satisfies the Jacobi identity [x, [y, z]] + [y, [z, x]] + [z, [x, y]] = 0.
 *
 * The Lie algebra of a Lie group is its tangent space at the identity; the bracket measures how far the group is
 * from commutative.
 *
 * A concrete algebra gives its bracket, dimension and coordinates in a fixed basis; addition, scaling, the zero
 * vector and the basis follow from the coordinates. Elements are plain values.
 *
 * @tparam Derived the concrete algebra (CRTP).
 * @tparam X       its element type.
 */
template <class Derived, class X>
class LieAlgebra : public AlgebraicStructure<X> {
public:
    using AlgebraicStructure<X>::AlgebraicStructure;
    /// The element type.
    using element_type = X;
    virtual ~LieAlgebra() = default;

    /** @brief The bracket [., .]. */
    virtual const AlgebraicOperation<X, Derived>& bracket_op() const = 0;
    /** @brief The dimension as a real vector space. */
    virtual std::size_t dimension() const = 0;
    /** @brief The coordinates of x in the algebra's basis (`dimension()` numbers). */
    virtual std::vector<double> coordinates(const X& x) const = 0;
    /** @brief The element with these coordinates. @throws std::invalid_argument unless there are `dimension()` of them. */
    virtual X from_coordinates(const std::vector<double>& c) const = 0;

    /** @brief [x, y]. */
    X bracket(const X& x, const X& y) const { return bracket_op().operate(x, y, static_cast<const Derived&>(*this)); }
    /** @brief x + y. */
    X add(const X& x, const X& y) const { return combine(1, x, 1, y); }
    /** @brief x - y. */
    X subtract(const X& x, const X& y) const { return combine(1, x, -1, y); }
    /** @brief s x. */
    X scale(double s, const X& x) const {
        auto c = coordinates(x);
        for (double& v : c) v *= s;
        return from_coordinates(c);
    }
    /** @brief The zero vector. */
    X zero() const { return from_coordinates(std::vector<double>(dimension(), 0.0)); }
    /** @brief The zero vector: the identity of addition. (The bracket has no identity element.) */
    X identity() const override { return zero(); }
    /** @brief The Euclidean length of x's coordinates. */
    double norm(const X& x) const {
        double s = 0;
        for (double v : coordinates(x)) s = std::hypot(s, v);
        return s;
    }
    /** @brief The basis vectors, in order. */
    std::vector<X> basis() const {
        std::vector<X> out;
        for (std::size_t i = 0; i < dimension(); ++i) {
            std::vector<double> c(dimension(), 0.0);
            c[i] = 1;
            out.push_back(from_coordinates(c));
        }
        return out;
    }
    /** @brief Whether x has `dimension()` coordinates, all finite. */
    bool contains(const X& x) const override {
        const auto c = coordinates(x);
        if (c.size() != dimension()) return false;
        for (double v : c)
            if (!std::isfinite(v)) return false;
        return true;
    }
    /** @brief A sample (the algebra is infinite): the basis. */
    std::vector<X> elements() const override { return basis(); }

private:
    X combine(double a, const X& x, double b, const X& y) const {
        auto cx = coordinates(x);
        const auto cy = coordinates(y);
        for (std::size_t i = 0; i < cx.size(); ++i) cx[i] = a * cx[i] + b * cy[i];
        return from_coordinates(cx);
    }
};

} // namespace abstract_algebra
} // namespace cppmath
