#pragma once
#include "cppmath/diffeq/problem.hpp"
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace cppmath {
namespace diffeq {

/**
 * @brief The subscript name of a partial derivative, used while computing: u_x, u_xx, u_xt (the variables in
 *        `independents` order, whatever order they were written in).
 * @throws std::invalid_argument if a variable is not one of `independents`.
 */
std::string subscripted(const std::string& u, std::vector<std::string> by, const std::vector<std::string>& independents);

/**
 * @brief Each diff(u, ...) becomes its subscript name (diff(u, t, x) → u_xt).
 *
 * Mixed partials are put in the order of `independents`, which is right for smooth solutions (Clairaut's theorem).
 * @throws std::invalid_argument for a derivative of another function, or by a variable not in `independents`.
 */
core::ExprPtr to_subscripts(const core::Expression& e, const std::string& u, const std::vector<std::string>& independents);

/** @brief The reverse: subscript names u_x, u_xt, ... become diff nodes; other names are left alone. */
core::ExprPtr from_subscripts(const core::Expression& e, const std::string& u, const std::vector<std::string>& independents);

/** @brief The type of a PDE, as its classification decides. */
enum class PdeType {
    Elliptic,     ///< second order, B² − AC < 0 (Laplace)
    Parabolic,    ///< second order, B² − AC = 0 (heat)
    Hyperbolic,   ///< second order, B² − AC > 0 (wave)
    Mixed,        ///< second order, with a discriminant whose sign varies (Tricomi's y u_xx + u_yy = 0)
    Transport,    ///< first order and linear: a u_t + b u_x = c u + d
    Quasilinear,  ///< first order, linear in the derivatives with coefficients depending on u (Burgers)
    Other         ///< anything else: higher order, more variables, or fully nonlinear
};

/** @brief What `Pde::classify` finds. */
struct Classification {
    unsigned order = 0;      ///< the highest total order of a derivative
    bool linear = false;     ///< linear in u and all its derivatives
    PdeType type = PdeType::Other;  ///< the type
    ExprRef discriminant;    ///< for second order in two variables: B² − AC (may depend on position), else null
    std::string description; ///< in words: "parabolic (B² − AC = 0)", "hyperbolic where y < 0, elliptic where y > 0"
};

/**
 * @brief A partial differential equation lhs = rhs for one unknown function `dependent` of the variables
 *        `independents`.
 *
 * As for `Ode`, the sides hold `diff` nodes, and `residual()` uses names instead: u_x, u_xx, u_xt, ordinary variables
 * that can be differentiated, substituted and evaluated. The order of `independents` is the canonical order of mixed
 * partials; by convention space variables come first, then t.
 */
struct Pde {
    ExprRef lhs;                           ///< the left side
    ExprRef rhs;                           ///< the right side
    std::string dependent;                 ///< u
    std::vector<std::string> independents; ///< e.g. {x, t} or {x, y}
    unsigned order = 0;                    ///< the highest total order
    bool linear = false;                   ///< linear in u and its derivatives

    /**
     * @brief From an equation (or an expression meaning = 0), with derivatives as `diff` nodes or subscript names.
     * @throws std::invalid_argument if there is no partial derivative of `dependent`.
     */
    static Pde from(const core::Expression& equation, const std::string& dependent, const std::vector<std::string>& independents);

    /** @brief lhs − rhs, simplified, with derivatives as subscript names. */
    core::ExprPtr residual() const;
    /** @brief Order, linearity and type; see `Classification`. */
    Classification classify() const;
    /** @brief `u_t = 2 * u_xx`, with subscript names. */
    std::string toString() const;
    /** @brief The same in LaTeX, with \\partial. */
    std::string toLatex() const;
};

/** @brief A closed interval [lo, hi] of one variable; hi may be infinite (t ≥ 0). */
struct Interval {
    double lo = 0;                                          ///< the lower end
    double hi = std::numeric_limits<double>::infinity();    ///< the upper end
};

/**
 * @brief A condition on one edge of the domain: an initial condition u(x, 0) = f(x), or a boundary condition
 *        u(0, t) = g(t) (Dirichlet) or u_x(1, t) = h(t) (Neumann).
 */
struct PdeCondition {
    std::string variable;             ///< the variable held fixed: t for an initial condition, x for a boundary
    double at = 0;                    ///< its value there
    std::vector<std::string> derivative;  ///< the derivative taken: {} for u, {"t"} for u_t, {"x"} for u_x
    ExprRef value;                    ///< a function of the other variables
};

/** @brief A PDE with its domain and conditions. */
struct PdeProblem {
    Pde pde;                                      ///< the equation
    std::map<std::string, Interval> domain;       ///< an interval per variable
    std::vector<PdeCondition> conditions;         ///< initial and boundary conditions
    std::vector<std::string> periodic;            ///< variables with periodic boundaries

    /** @brief The condition fixing `variable` at `at` with `derivative`, or nullptr. */
    const PdeCondition* find(const std::string& variable, double at, const std::vector<std::string>& derivative = {}) const;
};

/** @brief Choices for `parse_pde`; empty fields are found from the text. */
struct PdeOptions {
    std::string dependent;                 ///< default: the function in the derivatives, else u
    std::vector<std::string> independents; ///< default: the variables of the derivatives and conditions (space first, then t)
    solve::Syntax syntax = solve::Syntax::Auto;  ///< which syntax the text is in
};

/**
 * @brief Reads a PDE and its conditions and domain, separated by `;`, new lines or (in LaTeX) `\\`.
 *
 * - **Derivatives:** `u_t`, `u_xx`, `u_{xt}` (both syntaxes), `diff(u, x, x)` (plain),
 *   `\frac{\partial^{2} u}{\partial x^{2}}` (LaTeX). `u(x, t)` in the equation means u.
 * - **Conditions:** `u(x, 0) = sin(pi*x)`, `u_t(x, 0) = 0`, `u(0, t) = 0`, `u_x(1, t) = 0`: one argument is a
 *   number, which fixes that variable there.
 * - **Domain:** `x in [0, 1]`, or inferred: the boundary conditions' points for a space variable, and [first
 *   condition, ∞) for t. `periodic in x` makes x periodic.
 * @throws core::parse::ParseError for malformed text; std::invalid_argument if there is not exactly one equation, or a
 *         condition fixes no variable or several.
 */
PdeProblem parse_pde(const std::string& text, const PdeOptions& options = {});

} // namespace diffeq
} // namespace cppmath
