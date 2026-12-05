#pragma once
#include "cppmath/core/Expression.hpp"
#include "cppmath/numerics/root.hpp"
#include <string>
#include <vector>

/**
 * @brief Root finding on core expressions in one variable: the bridge between the symbolic and numerical sides.
 */
namespace cppmath {
namespace numerics {

/**
 * @brief The expression as a function of `var`, evaluated over the reals (`core::evaluate_real`).
 *
 * The function throws where the expression is undefined: std::invalid_argument for a bad domain (log of a negative),
 * std::out_of_range if another variable is unbound.
 */
RealFunction as_function(const core::Expression& expr, const std::string& var);

/**
 * @brief Newton's method on an expression, with the derivative found symbolically by `calculus::differentiate`.
 * @throws std::invalid_argument as `numerics::newton`, or if the expression can't be differentiated.
 */
double newton(const core::Expression& expr, const std::string& var, double x0, double tolerance = 1e-12,
              int max_iterations = 100);

/**
 * @brief The roots of an expression in [a, b], ascending: every sign change found by sampling, refined by Brent's method.
 *
 * A sign change at a pole (1/x at 0) is not a root; it is recognised by |f| staying large there and left out. Roots
 * where f touches 0 without changing sign (x² at 0), or closer together than the sampling, can be missed.
 * @throws std::invalid_argument as `sign_changes`.
 */
std::vector<double> find_roots(const core::Expression& expr, const std::string& var, double a, double b,
                               int samples = 2000, double tolerance = 1e-12);

} // namespace numerics
} // namespace cppmath
