#pragma once
#include "Expression.hpp"

namespace cppmath {
namespace core {

/**
 * @brief Rewrite every `apply(lambda(x, body), a)` to `body` with x replaced by a (β-reduction), innermost first.
 *
 * Purely syntactic, using capture-avoiding substitution. One pass reduces everything: a lambda takes and returns
 * a Real, so a reduction can't create another.
 */
ExprPtr beta_reduce(const Expression& expr);

} // namespace core
} // namespace cppmath
