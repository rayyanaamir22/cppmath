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

/** @brief Shortest decimal text that parses back to exactly `v` (e.g. 0.1 -> "0.1"); see utils::format_number. */
std::string format_number(double v);

} // namespace core
} // namespace cppmath
