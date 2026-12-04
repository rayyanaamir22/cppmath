#pragma once
#include "cppmath/abstract_algebra/group/Group.hpp"
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>

namespace cppmath {
namespace abstract_algebra {

/** @brief A group product given by a function: associative, with the given identity. Saves an operation class per group. */
template <class Element, class Structure>
class LieGroupProduct : public AlgebraicOperation<Element, Structure> {
public:
    /**
     * @param name        the operation's name.
     * @param product     a * b.
     * @param identity    the identity element.
     * @param commutative whether a * b = b * a for all a and b.
     */
    LieGroupProduct(std::string name, std::function<Element(const Element&, const Element&)> product, Element identity,
                    bool commutative)
        : AlgebraicOperation<Element, Structure>(std::move(name), 2), product_(std::move(product)),
          identity_(std::move(identity)), commutative_(commutative) {}
    /** @brief a * b. */
    Element operate(const Element& a, const Element& b, const Structure&) const override { return product_(a, b); }
    bool is_associative(const Structure&) const override { return true; }
    bool is_commutative(const Structure&) const override { return commutative_; }
    bool has_identity(const Structure&) const override { return true; }
    Element identity(const Structure&) const override { return identity_; }

private:
    std::function<Element(const Element&, const Element&)> product_;
    Element identity_;
    bool commutative_;
};

/**
 * @brief A Lie group: a group that is also a smooth manifold, so that its elements vary continuously.
 *
 * The continuous counterpart of `FiniteGroup`. Its Lie algebra 𝔤 is the tangent space at the identity: the
 * velocities of curves through it. The exponential map exp: 𝔤 → G sends a velocity X to where moving at that constant
 * velocity for unit time ends up, so t ↦ exp(tX) is a one-parameter subgroup; `log` inverts it near the identity.
 *
 * Elements are plain values (matrices, quaternions), compared to a tolerance through `distance`, since they are
 * computed in floating point.
 *
 * @tparam Derived the concrete group (CRTP).
 * @tparam Element its element type.
 * @tparam Algebra its Lie algebra, a `LieAlgebra`.
 */
template <class Derived, class Element, class Algebra>
class LieGroup : public Group<Derived, Element> {
public:
    /// Elements of the Lie algebra: tangent vectors at the identity.
    using algebra_element = typename Algebra::element_type;

    /**
     * @param name      the group's name.
     * @param tolerance how close two elements must be (in `distance`) to count as equal.
     * @throws std::invalid_argument if the tolerance is negative or NaN.
     */
    LieGroup(const std::string& name, double tolerance) : Group<Derived, Element>(name, 0), tolerance_(tolerance) {
        if (!(tolerance >= 0)) throw std::invalid_argument("LieGroup: the tolerance must not be negative");
    }

    /** @brief The Lie algebra: the tangent space at the identity. */
    virtual const Algebra& algebra() const = 0;
    /** @brief The exponential map: where the one-parameter subgroup with velocity X is at time 1. */
    virtual Element exp(const algebra_element& x) const = 0;
    /**
     * @brief A logarithm: an X with exp(X) = g, the smallest one where there is a choice.
     *
     * The exponential map of a compact group is onto but not one-to-one, so far from the identity several X share an
     * exp; the concrete group documents its choice.
     */
    virtual algebra_element log(const Element& g) const = 0;
    /** @brief A distance between elements, zero exactly for equal ones. */
    virtual double distance(const Element& a, const Element& b) const = 0;
    /**
     * @brief The adjoint action Ad_g(X): the velocity of t ↦ g exp(tX) g⁻¹ at 0, that is, X seen from the frame g.
     *
     * For a matrix group it is g X g⁻¹. Ad_g is a Lie algebra automorphism, Ad_{gh} = Ad_g Ad_h, and
     * g exp(X) g⁻¹ = exp(Ad_g X).
     */
    virtual algebra_element adjoint(const Element& g, const algebra_element& x) const = 0;

    /// The dimension of the group as a manifold, which is that of its algebra.
    std::size_t dimension() const { return algebra().dimension(); }
    /// The tolerance `equal` uses.
    double tolerance() const { return tolerance_; }
    /** @brief Whether `distance(a, b)` is within the tolerance. */
    bool equal(const Element& a, const Element& b) const override { return distance(a, b) <= tolerance_; }

private:
    double tolerance_;
};

} // namespace abstract_algebra
} // namespace cppmath
