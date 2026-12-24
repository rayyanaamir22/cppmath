#pragma once
#include "Evaluate.hpp"

namespace cppmath {
namespace core {

/**
 * @brief The standard operators interpreted on doubles.
 *
 * Bad domains throw std::invalid_argument rather than returning NaN/inf:
 * division by zero, log of x <= 0, sqrt of x < 0, and pow with an undefined result.
 *
 * Binders: `sum(i, lo, hi, body)` and `prod(i, lo, hi, body)` run `i` over the
 * integers lo..hi (an empty range gives 0 and 1). The bounds must be finite
 * integers and the range at most 10,000,000 terms, otherwise `std::invalid_argument`.
 *
 * `integral(x, a, b, f)` is computed numerically (adaptive Gauss-Kronrod, aiming for a relative error of 1e-10) over
 * finite bounds; it throws if it doesn't converge. `n!` needs a non-negative integer up to 170. The imaginary unit `i`
 * throws: it isn't real (see `evaluate_complex`).
 */
const Interpretation<double>& real_interpretation();

/**
 * @brief Evaluate over the reals. Variables are read from `env` (default: none bound).
 * @throws std::out_of_range for an unbound variable or an operator with no meaning over the reals;
 *         std::invalid_argument for a bad domain (see real_interpretation).
 */
double evaluate_real(const Expression& expr, const Environment<double>& env = Environment<double>());

} // namespace core
} // namespace cppmath
