#pragma once
#include <functional>
#include <stdexcept>
#include <vector>

/**
 * @brief Algorithms on Lie algebras and Lie groups: checking the axioms, velocities, and integrating motion.
 */
namespace cppmath {
namespace abstract_algebra {

/**
 * @brief Whether the Lie algebra axioms hold on these samples, to within `tolerance` (relative to the sizes involved):
 *        bilinearity of the bracket in each slot, antisymmetry [x, y] = -[y, x], and the Jacobi identity.
 */
template <class L>
bool check_lie_axioms(const L& algebra, const std::vector<typename L::element_type>& samples, double tolerance = 1e-12) {
    auto close = [&](const typename L::element_type& a, const typename L::element_type& b, double scale) {
        return algebra.norm(algebra.subtract(a, b)) <= tolerance * (1 + scale);
    };
    for (const auto& x : samples)
        for (const auto& y : samples) {
            const double xy = algebra.norm(x) * algebra.norm(y);
            if (!close(algebra.bracket(x, y), algebra.scale(-1, algebra.bracket(y, x)), xy)) return false;
            if (!close(algebra.bracket(algebra.scale(2.5, x), y), algebra.scale(2.5, algebra.bracket(x, y)), 2.5 * xy))
                return false;
            for (const auto& z : samples) {
                const double xyz = xy * algebra.norm(z);
                if (!close(algebra.bracket(algebra.add(x, y), z), algebra.add(algebra.bracket(x, z), algebra.bracket(y, z)),
                           (algebra.norm(x) + algebra.norm(y)) * algebra.norm(z)))
                    return false;
                const auto jacobi = algebra.add(algebra.add(algebra.bracket(x, algebra.bracket(y, z)),
                                                            algebra.bracket(y, algebra.bracket(z, x))),
                                                algebra.bracket(z, algebra.bracket(x, y)));
                if (algebra.norm(jacobi) > tolerance * (1 + xyz)) return false;
            }
        }
    return true;
}

/**
 * @brief The velocity of a curve in G at time t, as an element of the Lie algebra: log(c(t)⁻¹ c(t + h)) / h.
 *
 * Velocities live in different tangent spaces at different points; multiplying by c(t)⁻¹ moves each one back to the
 * identity, where they can be compared (the body-frame angular velocity, for rotations). A finite difference, so
 * accurate to about h.
 */
template <class G>
typename G::algebra_element body_velocity(const G& group, const std::function<typename G::element_type(double)>& curve,
                                          double t, double h = 1e-6) {
    const auto step = group.log(group.compose(group.inverse(curve(t)), curve(t + h)));
    return group.algebra().scale(1 / h, step);
}

/**
 * @brief Follows a body-frame velocity ω(t) from g(t0) = g0 to time t1: each step g ← g exp(ω dt), with ω taken at the
 *        middle of the step.
 *
 * Every step multiplies by a group element, so the result stays in the group (a rotation stays a rotation) however
 * long it runs; integrating coordinates such as Euler angles instead fails where they are singular. A constant ω gives
 * exp((t1 - t0) ω) exactly, since exp(sX) exp(tX) = exp((s + t)X).
 * @throws std::invalid_argument if `steps` is 0.
 */
template <class G>
typename G::element_type integrate(const G& group, typename G::element_type g0,
                                   const std::function<typename G::algebra_element(double)>& omega, double t0, double t1,
                                   std::size_t steps) {
    if (steps == 0) throw std::invalid_argument("integrate: needs at least one step");
    const double dt = (t1 - t0) / static_cast<double>(steps);
    for (std::size_t i = 0; i < steps; ++i) {
        const double middle = t0 + (static_cast<double>(i) + 0.5) * dt;
        g0 = group.compose(g0, group.exp(group.algebra().scale(dt, omega(middle))));
    }
    return g0;
}

} // namespace abstract_algebra
} // namespace cppmath
