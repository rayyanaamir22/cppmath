#pragma once
#include "cppmath/calculus/integrate.hpp"
#include "cppmath/calculus/multivariable.hpp"
#include "cppmath/core/Steps.hpp"
#include <optional>
#include <string>
#include <vector>

/**
 * @brief Line integrals, conservative fields, and the fundamental theorem for line integrals (the gradient theorem);
 *        Green's theorem on rectangles.
 *
 * **The gradient theorem.** If C is a smooth curve from p to q and f is continuously differentiable on an open set
 * containing C, then ∫_C ∇f · dr = f(q) − f(p). It is the fundamental theorem of calculus along a curve: the integral
 * depends only on the ends, so a field with a potential (a **conservative** field) has zero circulation around every
 * closed curve.
 *
 * **Green's theorem.** For a region D bounded by a positively oriented (counterclockwise) curve ∂D, and P, Q with
 * continuous partials, ∮_{∂D} P dx + Q dy = ∬_D (∂Q/∂x − ∂P/∂y) dA.
 */
namespace cppmath {
namespace calculus {

/** @brief A parametrised curve r(t) = (x₁(t), ..., xₙ(t)) for t from `from` to `to`. Move-only (it owns its trees). */
struct Curve {
    ExpressionVector point;   ///< the components x_i(t), one per variable
    std::string parameter;    ///< t
    core::ExprPtr from;       ///< the start, a closed expression
    core::ExprPtr to;         ///< the end, a closed expression
};

/**
 * @brief A potential of the field F, f with ∇f = F, or nothing if F is not conservative (or none is found).
 *
 * F is conservative on a simply connected region exactly when its Jacobian is symmetric, ∂F_i/∂x_j = ∂F_j/∂x_i; in
 * three dimensions that is curl F = 0. Then f is built one variable at a time: f = ∫ F₁ dx₁, and for each next x_k
 * the part of F_k that ∂f/∂x_k doesn't account for is integrated in x_k and added. The result is checked: ∇f = F at
 * sample points.
 *
 * A field that is curl-free only away from a hole, such as (−y, x)/(x² + y²) around the origin, has a potential only
 * on part of the plane (here an angle, atan(y/x)); `line_integral` checks the gradient theorem's answer against the
 * parametrised integral for that reason.
 * @throws std::invalid_argument if F and vars differ in size.
 */
std::optional<core::ExprPtr> potential(const ExpressionVector& field, const std::vector<std::string>& vars);

/**
 * @brief ∫_C F · dr, the work done by F along C.
 *
 * With a potential f, by the gradient theorem: f(r(b)) − f(r(a)), exactly, whatever the path. This is checked against
 * the integral of the parametrisation numerically, which catches a potential that is not continuous along C.
 * Otherwise, by the parametrisation: ∫ₐᵇ F(r(t)) · r′(t) dt, through `definite_integral` (exact where an
 * antiderivative exists, else numerical).
 * @param steps if not null: the potential and the theorem, or the parametrised integrand and its integral's steps.
 * @throws std::invalid_argument if the sizes differ, the bounds are not closed, or the curve's components hold
 *         variables other than its parameter; std::domain_error if the integral diverges.
 */
IntegralResult line_integral(const ExpressionVector& field, const std::vector<std::string>& vars, const Curve& curve,
                             core::StepLog* steps = nullptr);

/**
 * @brief ∫_C f ds = ∫ₐᵇ f(r(t)) |r′(t)| dt, the integral of a function along C with respect to arc length (its length
 *        when f = 1).
 * @throws as `line_integral`.
 */
IntegralResult scalar_line_integral(const core::Expression& f, const std::vector<std::string>& vars, const Curve& curve,
                                    core::StepLog* steps = nullptr);

/**
 * @brief Green's theorem on the rectangle [x0, x1] x [y0, y1]: the counterclockwise circulation ∮ P dx + Q dy,
 *        computed as the double integral of ∂Q/∂x − ∂P/∂y.
 * @throws as `double_integral`.
 */
IntegralResult green_rectangle(const core::Expression& p, const core::Expression& q, const std::string& x,
                               const core::Expression& x0, const core::Expression& x1, const std::string& y,
                               const core::Expression& y0, const core::Expression& y1);

} // namespace calculus
} // namespace cppmath
