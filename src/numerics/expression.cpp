#include "cppmath/numerics/expression.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include <cmath>
#include <memory>

namespace cppmath {
namespace numerics {

RealFunction as_function(const core::Expression& expr, const std::string& var) {
    std::shared_ptr<const core::Expression> e = expr.clone();   // the function may outlive the caller's expression
    return [e, var](double x) {
        core::Environment<double> env;
        env.bind(var, x);
        return core::evaluate_real(*e, env);
    };
}

double newton(const core::Expression& expr, const std::string& var, double x0, double tolerance, int max_iterations) {
    const core::ExprPtr derivative = calculus::differentiate(expr, var);
    return newton(as_function(expr, var), as_function(*derivative, var), x0, tolerance, max_iterations);
}

std::vector<double> find_roots(const core::Expression& expr, const std::string& var, double a, double b, int samples,
                               double tolerance) {
    const RealFunction f = as_function(expr, var);
    std::vector<double> roots;
    for (const auto& bracket : sign_changes(f, a, b, samples)) {
        double root;
        try {
            root = bracket.first == bracket.second ? bracket.first : brent(f, bracket.first, bracket.second, tolerance);
        } catch (const std::exception&) {
            continue;   // undefined inside the bracket
        }
        // At a root |f| is near rounding level; next to a pole it is large on both sides, and Brent homes in on the pole.
        double size = 1;
        try {
            size += std::fabs(f(bracket.first)) + std::fabs(f(bracket.second));
        } catch (const std::exception&) {
        }
        double residual;
        try {
            residual = std::fabs(f(root));
        } catch (const std::exception&) {
            continue;
        }
        if (!(residual <= 1e-6 * size)) continue;
        if (root != 0 && std::fabs(root) <= tolerance) {   // a root at 0 is found as 1e-16 or so: say 0 if that fits as well
            try {
                if (std::fabs(f(0)) <= residual) root = 0;
            } catch (const std::exception&) {
            }
        }
        if (roots.empty() || std::fabs(root - roots.back()) > tolerance * (1 + std::fabs(root))) roots.push_back(root);
    }
    return roots;
}

} // namespace numerics
} // namespace cppmath
