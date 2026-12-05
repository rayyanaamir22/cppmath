#pragma once
#include "Expression.hpp"
#include <string>

namespace cppmath {
namespace core {

/**
 * @brief Canonical text form of an expression, driven by each Operator's Notation.
 *
 *   Atom          pi
 *   Prefix        (-x), (not p)
 *   Postfix       (n!)
 *   Infix         (x + y)
 *   FunctionCall  sin(x), max(x, y, z)
 *   Binder        sum(i, 1, 10, (i ^ 2))   (bound variable first, body last)
 *   Bracket       [0, 1)  or  {1, 2, 3}    (the operator's two delimiters around the elements)
 *   SetBuilder    {x in A | (x > 0)}
 *
 * Always fully parenthesised, so no precedence knowledge is needed to read it
 * back. Numbers use the shortest decimal text that parses back to the same
 * double. This is what `Expression::toString()` returns.
 */
std::string print(const Expression& expr);

/**
 * @brief Text with only the parentheses that precedence requires: `2 * x ^ 2 + 1`.
 *
 * Parsing it gives back an equal tree, like `print`, but it is meant for people: the canonical
 * form stays `print` / `toString()`.
 */
std::string pretty(const Expression& expr);

/**
 * @brief LaTeX for an expression: `\frac{1}{x} = 5`, `x^{2} - 3x + 1`, `\sum_{i=1}^{n} i^{2}`.
 *
 * Minimal parentheses (as `pretty`), written `\left( \right)`. A one-letter variable is itself, a Greek one its
 * command, `x₁` is `x_{1}`, `v_max` is `v_{max}`, and any other name `\operatorname{name}`. An operator with no LaTeX form
 * of its own is written `\operatorname{name}\left(…\right)`. Numbers are written in full, without exponents (1e-05
 * would read as 1·e - 5). `parse::LatexParser().parse(latex(e))` equals `e`.
 */
std::string latex(const Expression& expr);

/** @brief Shortest decimal text that parses back to exactly `v` (e.g. 0.1 -> "0.1"); see utils::format_number. */
std::string format_number(double v);

} // namespace core
} // namespace cppmath
