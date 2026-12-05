#pragma once
#include "cppmath/core/Expression.hpp"
#include "cppmath/numerics/ode.hpp"
#include "cppmath/solve/problem.hpp"
#include <memory>
#include <string>
#include <vector>

/**
 * @brief Differential equations: reading them (`problem.hpp`), solving them (`solve.hpp`), and their answers
 *        (`solution.hpp`). Ordinary equations for now; the representation (`diff` nodes) is shared with PDEs.
 */
namespace cppmath {
namespace diffeq {

/// A shared, immutable expression (as in solve).
using ExprRef = std::shared_ptr<const core::Expression>;

/** @brief `y` with k primes: the name the k-th derivative goes by while computing (y, y', y''). */
std::string primed(const std::string& y, unsigned k);

/**
 * @brief The same expression with each primed name y', y'', ... of `dependent` replaced by diff(y, x), diff(y, x, x), ...
 * @throws std::invalid_argument if another primed name appears.
 */
core::ExprPtr to_derivatives(const core::Expression& e, const std::string& dependent, const std::string& independent);

/**
 * @brief The reverse: each diff(y, x, ..., x) of `dependent` becomes the primed name y', y'', ...
 * @throws std::invalid_argument for a derivative by another variable (a partial derivative) or of another function.
 */
core::ExprPtr to_primes(const core::Expression& e, const std::string& dependent, const std::string& independent);

/**
 * @brief An ordinary differential equation lhs = rhs for one unknown function `dependent` of `independent`.
 *
 * The sides hold derivatives as `diff` nodes (`diff(y, x, x)` is y''). For computing, `residual()` and
 * `highest_derivative()` use the primed names instead, which are ordinary variables, so they can be differentiated,
 * substituted and evaluated by the rest of the library.
 */
struct Ode {
    ExprRef lhs;              ///< the left side
    ExprRef rhs;              ///< the right side
    std::string dependent;    ///< the unknown function, e.g. y
    std::string independent;  ///< its variable, e.g. x
    unsigned order = 0;       ///< the highest derivative that appears
    bool linear = false;      ///< linear in y, y', ..., y^(order) (the coefficients may depend on x)

    /**
     * @brief From an equation (or an expression meaning "= 0"), with derivatives as `diff` nodes or primed names.
     * @throws std::invalid_argument if there is no derivative of `dependent`, or a partial derivative.
     */
    static Ode from(const core::Expression& equation, const std::string& dependent, const std::string& independent);

    /** @brief lhs − rhs, simplified, with the derivatives as primed names: its zeros are the equation. */
    core::ExprPtr residual() const;
    /**
     * @brief F with y^(n) = F(x, y, ..., y^(n−1)), when the equation is linear in its highest derivative
     *        (with primed names).
     * @throws std::invalid_argument if it isn't, or the coefficient of y^(n) is 0.
     */
    core::ExprPtr highest_derivative() const;
    /**
     * @brief The equivalent first-order system on Y = (y, y', ..., y^(n−1)): Y_k' = Y_{k+1}, Y_{n−1}' = F.
     * @throws std::invalid_argument as `highest_derivative`.
     */
    numerics::OdeFunction system() const;
    /** @brief `lhs = rhs` in plain text, with derivatives written y', y''. */
    std::string toString() const;
    /** @brief `lhs = rhs` in LaTeX, with derivatives written \frac{dy}{dx}. */
    std::string toLatex() const;
};

/** @brief A condition y^(k)(at) = value, such as y(0) = 1 or y'(0) = 0. */
struct Condition {
    unsigned derivative = 0;  ///< k: 0 for y, 1 for y', ...
    ExprRef at;               ///< the point, a constant
    ExprRef value;            ///< the value there, a constant (or a parameter)
};

/** @brief A differential equation with any conditions: an initial value problem if they are all at one point. */
struct Problem {
    Ode ode;                            ///< the equation
    std::vector<Condition> conditions;  ///< y(0) = 1, y'(0) = 0, ...

    /** @brief Whether the conditions give y, y', ..., y^(n−1) at a single point, as numerical integration needs. */
    bool is_initial_value_problem() const;
};

/** @brief Choices for `parse_problem`; empty names are found from the text. */
struct ProblemOptions {
    std::string dependent;      ///< the unknown function; default: the name with primes or in a derivative, else y
    std::string independent;    ///< its variable; default: the one in a derivative or `y(t)`, else x if it appears, else t if it does, else x
    solve::Syntax syntax = solve::Syntax::Auto;  ///< which syntax the text is in
};

/**
 * @brief Reads a differential equation and its conditions, separated by `;`, new lines or (in LaTeX) `\\`.
 *
 * Derivatives may be written y', y'' (both syntaxes), `diff(y, x)` (plain) or `\frac{dy}{dx}`, `\frac{d^{2}y}{dx^{2}}`
 * (LaTeX). y(x) in the equation means y. A condition is `y(0) = 1`, `y'(0) = 0`.
 * @code
 *   auto p = diffeq::parse_problem("y'' + y = 0; y(0) = 1; y'(0) = 0");
 *   p.ode.order;   // 2
 * @endcode
 * @throws core::parse::ParseError for malformed text; std::invalid_argument if there is no equation, more than one,
 *         or a condition is not at a constant point.
 */
Problem parse_problem(const std::string& text, const ProblemOptions& options = {});

} // namespace diffeq
} // namespace cppmath
