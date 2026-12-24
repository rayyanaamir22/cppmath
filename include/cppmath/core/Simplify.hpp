#pragma once
#include "Expression.hpp"

namespace cppmath {
namespace core {

/**
 * @brief A tidied copy of `expr`: constants folded and trivial identities removed.
 *
 * Rewrites bottom-up with these rules (over the standard operators `add sub mul div pow neg`
 * and a few functions); the input is never modified.
 *
 *  - **Identities:** `x+0 → x`, `x-0 → x`, `0-x → -x`, `x*1 → x`, `x*0 → 0`, `x*(-1) → -x`,
 *    `x/1 → x`, `x/x → 1`, `0/x → 0`, `x^1 → x`, `x^0 → 1`, `1^x → 1`, `x-x → 0`, `-(-x) → x`.
 *  - **Signs:** negations are pulled outward and cancelled: `x+(-y) → x-y`, `x-(-y) → x+y`,
 *    `(-x)*y → -(x*y)`, `(-x)*(-y) → x*y`, `x/(-y) → -(x/y)`.
 *  - **Constant folding** (only when the result is finite): `+ - * neg` of numbers; `/` when it
 *    divides exactly (`6/3 → 2`); fractions of integers exactly
 *    (`1/3 + 1/6 → (1 / 2)`, `4/6 → (2 / 3)`); `^` with a small non-negative integer exponent; and the exact values `sin(0)`, `tan(0)`, `cos(0)`, `exp(0)`, `log(1)`,
 *    `sqrt(0)`, `sqrt(1)`, `abs(number)`. Anything inexact (`sin(1)`) stays symbolic.
 *  - **Comparisons of numbers** are decided: `3 != 0 → true`, `1/3 < 1/2 → true` (exactly for fractions).
 *  - **Exact values:** `log(e) → 1`; `log(p) / log(q)` for positive rationals when it is rational
 *    (`log(8) / log(2) → 3`); `asin`, `acos`, `atan` at the standard arguments (`asin(1/2) → pi / 6`); `sin`, `cos`,
 *    `tan` at the multiples of pi/6 and pi/4 (`sin(pi) → 0`, `cos(2*pi/3) → (-(1 / 2))`); `sqrt` of a rational
 *    perfect square (`sqrt(9/4) → (3 / 2)`); rational powers with a rational root (`4^(3/2) → 8`); `exp(1) → e`.
 *  - **Parity:** `cos(-u) → cos(u)`, `cosh(-u) → cosh(u)`; `sin`, `tan` and `sinh` pull the sign out.
 *  - **Inverse functions:** `log(exp(u)) → u`, `exp(log(u)) → u`, `sqrt(u)^2 → u`; `abs` of `e`, `pi`, `exp(u)` or `abs(u)` is dropped.
 *  - **The imaginary unit:** `i^n` by n mod 4 (`i^2 → -1`, `i^3 → -i`, `i^(-1) → -i`), `i*i → -1` and
 *    `(x*i)*(y*i) → -(x*y)`, `x/i → -(x*i)`, `abs(i) → 1`; and Euler's formula where it is exact:
 *    `exp(i*pi) → -1`, `exp(i*pi/3) → 1/2 + sqrt(3)/2 * i` (see `rectangular` for the general case).
 *  - **Logic and sets:** units, zeros and repeats (`p and true → p`, `A U ∅ → A`, `A ∩ A → A`), `not not p → p`,
 *    complements of complements, and `if` with a known condition or equal branches.
 *  - **Binders:** their operands are simplified, the binder itself is kept (except an integral of 0, which is 0).
 *
 * Negative numbers are `neg(literal)` in this library, so a folded `-3` prints as `(-3)`.
 *
 * Like most computer-algebra simplifiers it treats these identities as always valid, so it
 * can remove a sub-expression that would have failed to evaluate: `0 * log(0)` becomes `0`
 * and `x - x` becomes `0` even where `x` is undefined. The result is equal to the input
 * wherever the input is defined.
 *
 * It is idempotent: `simplify(simplify(e))` equals `simplify(e)`. It does not combine like
 * terms (`x + x` stays; see `combine_like_terms`) or expand products.
 */
ExprPtr simplify(const Expression& expr);

/**
 * @brief `simplify`, then gather like terms and repeated factors: `x + x → 2 * x`, `x * x → x ^ 2`.
 *
 * Works on sums and products in any number of variables, with exact rational coefficients, and reorders them (terms
 * in order of first appearance with the constant last, factors alphabetically). It does not multiply out parentheses: `(x + 1) * (x + 1)`
 * becomes `(x + 1) ^ 2`. The same assumption as for `simplify` applies: identities are taken to hold everywhere. A decimal
 * coefficient is treated exactly (0.5 becomes 1/2). Sums whose coefficients don't fit exactly are left alone.
 */
ExprPtr combine_like_terms(const Expression& expr);

} // namespace core
} // namespace cppmath
