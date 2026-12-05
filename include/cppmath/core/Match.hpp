#pragma once
#include "Expression.hpp"
#include <functional>
#include <map>
#include <optional>
#include <string>

namespace cppmath {
namespace core {

/**
 * @brief What each pattern variable matched: name → the subtree of the subject.
 *
 * The pointers are non-owning and point into the subject passed to `match`, which must outlive the bindings.
 */
using Bindings = std::map<std::string, const Expression*>;

/**
 * @brief A test a pattern variable's candidate must pass, e.g. "contains x" or "is a positive integer".
 *
 * Called with the variable's name and the subtree it would match; return false to reject the match.
 */
using SlotTest = std::function<bool(const std::string& variable, const Expression& candidate)>;

/**
 * @brief Matches `subject` against `pattern`, a tree whose free variables stand for any subtree.
 *
 * - **Variables:** a variable of the pattern matches any subtree of the same sort that passes `test`. A variable that
 *   occurs twice (`a^{u} = a^{v}`) must match equal trees (`equals`).
 * - **Literals and operators:** a number matches the same number, and an operator node matches a node of the same
 *   operator whose arguments match in order. For a commutative operator (`+`, `*`) the swapped order is tried too, so
 *   `c u` matches `x \cdot 3` with c = 3, u = x when `test` says u must contain x.
 * - **Binders** (`sum`, `integral`, ...) in a pattern match only an equal subtree.
 *
 * Matching is purely structural: `2 x` doesn't match `u + c`, and a pattern for `u - c` doesn't match `u + (-3)`. Use
 * `simplify` on both first so they are in the same normal form.
 * @return the bindings, or nothing if there is no match. The bindings point into `subject`.
 */
std::optional<Bindings> match(const Expression& pattern, const Expression& subject, const SlotTest& test = nullptr);

/**
 * @brief The same, continuing from bindings already made: a variable bound in `given` must match an equal tree.
 *
 * Used to match the two sides of an equation one after the other, so that a variable on both sides (`a` in
 * `a^{u} = a^{v}`) means the same tree.
 */
std::optional<Bindings> match(const Expression& pattern, const Expression& subject, Bindings given,
                              const SlotTest& test = nullptr);

/**
 * @brief `replacement` with each variable named in `bindings` replaced by a copy of what it matched.
 *
 * Variables of `replacement` not in `bindings` are left alone (e.g. `k`, the integer of a periodic family).
 * @throws std::invalid_argument if a binding's sort doesn't fit the variable it replaces.
 */
ExprPtr instantiate(const Expression& replacement, const Bindings& bindings);

} // namespace core
} // namespace cppmath
