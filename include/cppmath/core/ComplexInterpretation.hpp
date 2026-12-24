#pragma once
#include "Evaluate.hpp"
#include <complex>

namespace cppmath {
namespace core {

/**
 * @brief The standard operators interpreted on complex numbers (`std::complex<double>`), with `i` the imaginary unit.
 *
 * Every function takes its principal value, as in `std::complex`:
 * - `sqrt` and `log` have their branch cut along the negative real axis, so sqrt(-4) = 2i and log(-1) = πi;
 * - `pow(a, b)` is exp(b log a). An integer exponent (up to 64 in size) is computed by repeated multiplication
 *   instead, so i^2 is exactly -1;
 * - `abs` is the modulus, a real number.
 *
 * Bad domains throw `std::invalid_argument`: division by zero, `log 0`, and results that aren't finite. `sum` and
 * `prod` need integer bounds with no imaginary part, as over the reals; `n!` needs a non-negative integer up to 170.
 * `integral` and the comparison and set operators have no complex meaning here.
 */
const Interpretation<std::complex<double>>& complex_interpretation();

/**
 * @brief Evaluate over ℂ. Variables are read from `env` (default: none bound).
 * @code
 *   evaluate_complex(*parser.parse("(1 + 2i)(3 - i)"));   // 5 + 5i
 *   evaluate_complex(*parser.parse("exp(i * pi)"));       // -1, up to rounding: Euler's identity
 * @endcode
 * @throws std::out_of_range for an unbound variable or an operator with no complex meaning;
 *         std::invalid_argument for a bad domain (see complex_interpretation).
 */
std::complex<double> evaluate_complex(const Expression& expr,
                                      const Environment<std::complex<double>>& env = Environment<std::complex<double>>());

} // namespace core
} // namespace cppmath
