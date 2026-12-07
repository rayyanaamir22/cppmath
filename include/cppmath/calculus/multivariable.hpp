#pragma once
#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/Environment.hpp"
#include "cppmath/linalg/matrix.hpp"
#include "cppmath/linalg/vector.hpp"
#include <string>
#include <vector>

/**
 * @brief Differential calculus in several variables: gradients, Jacobians, Hessians, divergence and the Laplacian.
 *
 * The results are expressions, so they can be printed, simplified, differentiated again or substituted into, and
 * `evaluate` turns them into a `linalg::Vector` or `linalg::Matrix<double>` at a point, which is what Newton's method
 * for systems and implicit ODE solvers need:
 * @code
 *   calculus::ExpressionVector F;
 *   F.push_back(parser.parse("x^2 + y^2 - 4"));
 *   F.push_back(parser.parse("x*y - 1"));
 *   calculus::ExpressionMatrix J = calculus::jacobian(F, {"x", "y"});   // [[2 * x, 2 * y], [y, x]]
 *   core::Environment<double> at;  at.bind("x", 1.0);  at.bind("y", 2.0);
 *   linalg::Matrix<double> m = calculus::evaluate(J, at);   // [[2, 4], [2, 1]]
 * @endcode
 */
namespace cppmath {
namespace calculus {

/// A column of expressions, e.g. a gradient or a vector field (f₁, ..., fₘ).
using ExpressionVector = std::vector<core::ExprPtr>;
/// A matrix of expressions, row by row: m[i][j] is the entry in row i, column j.
using ExpressionMatrix = std::vector<ExpressionVector>;

/**
 * @brief ∇f = (∂f/∂x₁, ..., ∂f/∂xₙ), each entry simplified.
 * @throws std::invalid_argument as `differentiate`.
 */
ExpressionVector gradient(const core::Expression& f, const std::vector<std::string>& vars,
                          const DerivativeRules& rules = DerivativeRules::standard());

/**
 * @brief The Jacobian matrix J[i][j] = ∂fᵢ/∂xⱼ of a map (f₁, ..., fₘ): m rows, one per function, and n columns.
 * @throws std::invalid_argument as `differentiate`, or if an entry of `functions` is null.
 */
ExpressionMatrix jacobian(const ExpressionVector& functions, const std::vector<std::string>& vars,
                          const DerivativeRules& rules = DerivativeRules::standard());

/**
 * @brief The Hessian H[i][j] = ∂²f/∂xᵢ∂xⱼ, symmetric (for smooth f the mixed partials agree, so each is computed once
 *        and copied across the diagonal).
 * @throws std::invalid_argument as `differentiate`.
 */
ExpressionMatrix hessian(const core::Expression& f, const std::vector<std::string>& vars,
                         const DerivativeRules& rules = DerivativeRules::standard());

/**
 * @brief The divergence ∇·F = Σ ∂Fᵢ/∂xᵢ of a vector field.
 * @throws std::invalid_argument if the field and `vars` differ in length, or as `differentiate`.
 */
core::ExprPtr divergence(const ExpressionVector& field, const std::vector<std::string>& vars,
                         const DerivativeRules& rules = DerivativeRules::standard());

/**
 * @brief The Laplacian Δf = Σ ∂²f/∂xᵢ², the trace of the Hessian.
 * @throws std::invalid_argument as `differentiate`.
 */
core::ExprPtr laplacian(const core::Expression& f, const std::vector<std::string>& vars,
                        const DerivativeRules& rules = DerivativeRules::standard());

/**
 * @brief The curl ∇×F of a vector field in three dimensions: (∂F₃/∂y − ∂F₂/∂z, ∂F₁/∂z − ∂F₃/∂x, ∂F₂/∂x − ∂F₁/∂y).
 * @throws std::invalid_argument unless the field and `vars` both have 3 entries, or as `differentiate`.
 */
ExpressionVector curl(const ExpressionVector& field, const std::vector<std::string>& vars,
                      const DerivativeRules& rules = DerivativeRules::standard());

/**
 * @brief The entries' values at a point, as a `linalg::Vector`.
 * @throws as `core::evaluate_real` (std::out_of_range for an unbound variable, std::invalid_argument off the domain).
 */
linalg::Vector evaluate(const ExpressionVector& v, const core::Environment<double>& point);

/**
 * @brief The entries' values at a point, as a `linalg::Matrix<double>`.
 * @throws std::invalid_argument if the rows have different lengths; otherwise as `core::evaluate_real`.
 */
linalg::Matrix<double> evaluate(const ExpressionMatrix& m, const core::Environment<double>& point);

} // namespace calculus
} // namespace cppmath
