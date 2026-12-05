#pragma once
#include "cppmath/core/Expression.hpp"
#include "cppmath/core/parse/Parser.hpp"
#include <memory>
#include <string>
#include <vector>

/**
 * @brief Solving equations: reading them, representing their solutions, and the solver itself (`solve.hpp`).
 */
namespace cppmath {
namespace solve {

/// A shared, immutable expression: equations and solutions are copied freely, and trees are never modified.
using ExprRef = std::shared_ptr<const core::Expression>;

/** @brief An equation lhs = rhs between Real expressions. */
struct Equation {
    ExprRef lhs;  ///< the left side
    ExprRef rhs;  ///< the right side

    /**
     * @brief From an expression: `a = b` gives lhs a and rhs b, and a Real expression e means e = 0.
     * @throws std::invalid_argument for anything else: an inequality, `and`, a set, or an equation between non-Reals.
     */
    static Equation from(const core::Expression& expr);
    /** @brief lhs - rhs, simplified: the solutions are its zeros. */
    core::ExprPtr difference() const;
    /** @brief The names of the Real variables in either side, sorted. */
    std::vector<std::string> variables() const;
    /** @brief `lhs = rhs`, with only the parentheses precedence needs. */
    std::string toString() const;
};

/**
 * @brief Equations written as text, separated by `;` or new lines: `"2x + y = 1; x - y = 2"`.
 *
 * Each statement is an equation (`x^2 = 2`) or an expression meaning "= 0" (`x^2 - 2`). Empty statements are skipped.
 * @param text     the equations.
 * @param declared sorts of variables that are not Real (rarely needed here, since equations are between Reals).
 * @throws core::parse::ParseError for malformed text, positioned in the whole text.
 * @throws std::invalid_argument if a statement is not an equation or expression (see `Equation::from`).
 */
std::vector<Equation> parse_equations(const std::string& text, const core::parse::SortDeclarations& declared = {});

} // namespace solve
} // namespace cppmath
