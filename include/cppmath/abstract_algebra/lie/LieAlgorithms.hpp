#pragma once
#include "cppmath/linalg/matrix.hpp"
#include <functional>
#include <stdexcept>
#include <vector>

/**
 * @brief Algorithms on Lie algebras and Lie groups: the axioms, velocities, integrating motion, the
 *        Baker–Campbell–Hausdorff series, adjoint representations, the Killing form, and homomorphisms.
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

/**
 * @brief The Baker–Campbell–Hausdorff series: the Z with exp(X) exp(Y) = exp(Z), up to brackets of `order` elements.
 *
 * Z = X + Y + ½[X, Y] + (1/12)([X, [X, Y]] + [Y, [Y, X]]) - (1/24)[Y, [X, [X, Y]]] + …
 * Everything past X + Y is brackets, which is why exp is a homomorphism exactly when X and Y commute. The series
 * converges near the identity; truncated at order n its error is of order |X|^(n+1). For a nilpotent algebra it
 * stops: on the Heisenberg algebra, order 2 is exact.
 * @throws std::invalid_argument unless `order` is 1, 2, 3 or 4.
 */
template <class L>
typename L::element_type bch(const L& algebra, const typename L::element_type& x, const typename L::element_type& y,
                             unsigned order = 4) {
    if (order < 1 || order > 4) throw std::invalid_argument("bch: order must be 1 to 4");
    auto z = algebra.add(x, y);
    if (order >= 2) z = algebra.add(z, algebra.scale(0.5, algebra.bracket(x, y)));
    if (order >= 3) {
        const auto xxy = algebra.bracket(x, algebra.bracket(x, y)), yyx = algebra.bracket(y, algebra.bracket(y, x));
        z = algebra.add(z, algebra.scale(1.0 / 12, algebra.add(xxy, yyx)));
    }
    if (order >= 4) z = algebra.subtract(z, algebra.scale(1.0 / 24, algebra.bracket(y, algebra.bracket(x, algebra.bracket(x, y)))));
    return z;
}

/**
 * @brief The matrix of ad_X = [X, ·] in the algebra's basis: column j holds the coordinates of [X, e_j].
 *
 * ad is the derivative of Ad at the identity, and a Lie algebra homomorphism into matrices:
 * ad_[X,Y] = ad_X ad_Y - ad_Y ad_X (which is the Jacobi identity again).
 */
template <class L>
linalg::Matrix<double> ad_matrix(const L& algebra, const typename L::element_type& x) {
    const std::size_t n = algebra.dimension();
    linalg::Matrix<double> m(n, n);
    const auto basis = algebra.basis();
    for (std::size_t j = 0; j < n; ++j) {
        const auto c = algebra.coordinates(algebra.bracket(x, basis[j]));
        for (std::size_t i = 0; i < n; ++i) m(i, j) = c[i];
    }
    return m;
}

/**
 * @brief The Killing form B(X, Y) = trace(ad_X ad_Y), a symmetric bilinear form on the algebra.
 *
 * It is invariant, B([Z, X], Y) + B(X, [Z, Y]) = 0, and it classifies: negative definite for the algebra of a
 * compact group such as SO(3) (B = -2 I on so(3)), nondegenerate exactly for semisimple algebras (Cartan's
 * criterion), and zero for nilpotent ones such as the Heisenberg algebra.
 */
template <class L>
double killing(const L& algebra, const typename L::element_type& x, const typename L::element_type& y) {
    const auto product = ad_matrix(algebra, x) * ad_matrix(algebra, y);
    double trace = 0;
    for (std::size_t i = 0; i < product.rows(); ++i) trace += product(i, i);
    return trace;
}

/** @brief The Killing form as a matrix in the algebra's basis: entry (i, j) is B(e_i, e_j). */
template <class L>
linalg::Matrix<double> killing_form(const L& algebra) {
    const auto basis = algebra.basis();
    linalg::Matrix<double> b(basis.size(), basis.size());
    for (std::size_t i = 0; i < basis.size(); ++i)
        for (std::size_t j = 0; j < basis.size(); ++j) b(i, j) = killing(algebra, basis[i], basis[j]);
    return b;
}

/** @brief The matrix of Ad_g in the algebra's basis: the adjoint representation of the group. Ad_{gh} = Ad_g Ad_h. */
template <class G>
linalg::Matrix<double> adjoint_matrix(const G& group, const typename G::element_type& g) {
    const auto& algebra = group.algebra();
    const std::size_t n = algebra.dimension();
    linalg::Matrix<double> m(n, n);
    const auto basis = algebra.basis();
    for (std::size_t j = 0; j < n; ++j) {
        const auto c = algebra.coordinates(group.adjoint(g, basis[j]));
        for (std::size_t i = 0; i < n; ++i) m(i, j) = c[i];
    }
    return m;
}

/**
 * @brief Ad_g(X) by its definition, the velocity of g exp(tX) g⁻¹ at 0, as a central difference. Accurate to about h²;
 *        for checking a group's exact `adjoint`.
 */
template <class G>
typename G::algebra_element numerical_adjoint(const G& group, const typename G::element_type& g,
                                              const typename G::algebra_element& x, double h = 1e-5) {
    const auto& algebra = group.algebra();
    auto at = [&](double t) { return group.log(group.compose(group.compose(g, group.exp(algebra.scale(t, x))), group.inverse(g))); };
    return algebra.scale(0.5 / h, algebra.subtract(at(h), at(-h)));
}

/**
 * @brief The differential at the identity of a homomorphism f: G → H, applied to X: the velocity of f(exp(tX)) at 0.
 *
 * A homomorphism of Lie groups induces a homomorphism of their algebras, and f(exp X) = exp(df(X)): the algebra
 * determines the group near the identity. A central difference, accurate to about h².
 */
template <class G, class H, class F>
typename H::algebra_element differential(const G& from, const H& to, F f, const typename G::algebra_element& x,
                                         double h = 1e-5) {
    const auto& algebra = from.algebra();
    const auto plus = to.log(f(from.exp(algebra.scale(h, x)))), minus = to.log(f(from.exp(algebra.scale(-h, x))));
    return to.algebra().scale(0.5 / h, to.algebra().subtract(plus, minus));
}

/**
 * @brief Whether φ: L → M respects the bracket on these samples, φ([X, Y]) = [φX, φY], and is linear, to within
 *        `tolerance` relative to the sizes involved.
 */
template <class L, class M, class Phi>
bool is_lie_algebra_homomorphism(const L& from, const M& to, Phi phi, const std::vector<typename L::element_type>& samples,
                                 double tolerance = 1e-12) {
    for (const auto& x : samples)
        for (const auto& y : samples) {
            const double size = 1 + to.norm(phi(x)) * to.norm(phi(y)) + to.norm(phi(x)) + to.norm(phi(y));
            if (to.norm(to.subtract(phi(from.bracket(x, y)), to.bracket(phi(x), phi(y)))) > tolerance * size) return false;
            if (to.norm(to.subtract(phi(from.add(x, from.scale(2.5, y))), to.add(phi(x), to.scale(2.5, phi(y))))) > tolerance * size)
                return false;
        }
    return true;
}

} // namespace abstract_algebra
} // namespace cppmath
