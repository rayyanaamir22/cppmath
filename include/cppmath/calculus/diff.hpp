#pragma once
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Expression.hpp"
#include "cppmath/core/Steps.hpp"
#include <functional>
#include <map>
#include <set>
#include <string>
#include <vector>

/**
 * @brief Calculus on symbolic expressions (differentiation so far).
 */
namespace cppmath {
namespace calculus {

/** @brief What a derivative rule is given when it differentiates one operator application. */
struct RuleContext {
    const core::Apply& node;          ///< the application being differentiated, e.g. `sin(u)`
    std::vector<core::ExprPtr>& d;    ///< d[i] is the derivative of node.args()[i]; a rule may move from it
    const std::string& var;           ///< the variable of differentiation
};

/**
 * @brief Derivative of one operator, written with the chain rule already applied.
 *
 * For `sin(u)` the rule returns `cos(u) * u'`: `node.args()[0]` is `u` and `d[0]` is `u'`.
 */
using DerivativeRule = std::function<core::ExprPtr(const RuleContext&)>;

/**
 * @brief A table of derivative rules, keyed by operator name.
 *
 * `standard()` covers the real-valued operators of `core::Signature::standard()` (`add sub mul div
 * pow neg sin cos tan exp log sqrt abs` and the constants `pi e inf`). Relations, logic and set
 * operators have no rule, since they are not real-valued, so differentiating them throws.
 * To differentiate an operator you added to a Signature, copy the standard table and `define` a
 * rule for it:
 *
 * @code
 *   calculus::DerivativeRules rules = calculus::DerivativeRules::standard();
 *   rules.define("sq", [](const calculus::RuleContext& c) {      // d/dx u^2 = 2 u u'
 *       return core::build::mul(core::build::mul(core::build::num(2), c.node.args()[0]->clone()),
 *                               std::move(c.d[0])); });
 * @endcode
 */
class DerivativeRules {
public:
    /** @brief Add or replace the rule for the operator called `op_name`. Returns *this for chaining. */
    DerivativeRules& define(const std::string& op_name, DerivativeRule rule);
    /// Whether there is a rule for `op_name`.
    bool defines(const std::string& op_name) const { return rules_.count(op_name) > 0; }
    /** @brief The rule for `op_name`. @throws std::invalid_argument if there is none. */
    const DerivativeRule& get(const std::string& op_name) const;

    /// The rules for the standard operators. A function-local static, so always safe to use.
    static const DerivativeRules& standard();

private:
    std::map<std::string, DerivativeRule> rules_;
};

/**
 * @brief The derivative d(expr)/d(var), simplified with `core::simplify`.
 *
 * Any variable other than `var` is treated as a constant. Works through `sum` binders when the
 * bounds do not depend on `var`: d/dx sum(i, lo, hi, f) = sum(i, lo, hi, df/dx). A `prod` gets the logarithmic
 * derivative d/dx prod(i, lo, hi, f) = prod(i, lo, hi, f) * sum(i, lo, hi, (df/dx) / f), which divides by each
 * factor, so it can't be evaluated where a factor is 0 (even though the product's derivative exists there).
 *
 * `integral(t, a, b, f)` follows Leibniz's rule, with bounds that may depend on `var`. `if(c, a, b)` is differentiated
 * branch by branch, which is right except possibly where the condition changes.
 *
 * Differentiate twice for a second derivative. Note the derivative of `abs` is `a/abs(a)`
 * (undefined at 0) and of `sqrt` is `1/(2*sqrt(a))`.
 *
 * @param rules rule table; defaults to `DerivativeRules::standard()`.
 * @param steps if not null, the rule used at each node that depends on `var` is recorded here, nested as the
 *        expression is (the sum rule, then the product rule for a term, then the chain rule inside it, ...).
 * @throws std::invalid_argument if an operator has no rule, a binder other than `sum`, `prod` and `integral` is
 *         met, or the bounds of a `sum` or `prod` depend on `var` (it is then not a differentiable function of it).
 */
core::ExprPtr differentiate(const core::Expression& expr, const std::string& var,
                            const DerivativeRules& rules = DerivativeRules::standard(), core::StepLog* steps = nullptr);

/// Which unknown functions depend on which variables: {"y", {"x"}} says y is a function of x.
using Dependencies = std::map<std::string, std::set<std::string>>;

/**
 * @brief The derivative of an expression containing unknown functions, for differential equations.
 *
 * A variable y with `var` in `dependencies[y]` is a function of var, so d/dvar y = diff(y, var), and
 * d/dvar diff(y, x) = diff(y, x, var). Other variables are constants, as in `differentiate`. Without an entry
 * for y, diff(y, x, ...) is taken to depend on the variables it is already differentiated by.
 * @code
 *   differentiate(*parser.parse("x * y"), "x", {{"y", {"x"}}});   // y + x * diff(y, x)
 * @endcode
 * @throws std::invalid_argument as `differentiate`, or for a `diff` whose arguments aren't variables.
 */
core::ExprPtr differentiate(const core::Expression& expr, const std::string& var, const Dependencies& dependencies,
                            const DerivativeRules& rules = DerivativeRules::standard());

} // namespace calculus
} // namespace cppmath
