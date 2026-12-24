#pragma once
#include "Expression.hpp"
#include "Steps.hpp"
#include <optional>
#include <utility>

namespace cppmath {
namespace core {

/** @brief The real and imaginary parts of an expression, a + b i, each free of the imaginary unit. */
struct ComplexParts {
    ExprPtr real;  ///< a, simplified
    ExprPtr imag;  ///< b, simplified (the literal 0 for a real expression)
};

/**
 * @brief Split an expression in the imaginary unit `i` into a + b i, with a and b free of i.
 *
 * Every variable is taken to be real, so `x + y i` has parts x and y. What it can split:
 * - `+ - *` and negation, with i·i = -1: (1 + 2i)(3 - i) is 5 + 5i;
 * - division, by multiplying by the conjugate: 1 / (1 + i) is 1/2 - i/2;
 * - integer powers (up to 64 in size), and **De Moivre's formula** (cos u + i sin u)^n = cos(nu) + i sin(nu);
 * - **Euler's formula** e^{a + b i} = e^a (cos b + i sin b), for `exp` and powers of `e`;
 * - `abs`, the modulus √(a² + b²).
 *
 * Anything else that holds i (sin(i), a sum over i, i in an exponent other than e's) can't be split: then nothing
 * is returned.
 */
std::optional<ComplexParts> complex_parts(const Expression& e);

/**
 * @brief The expression written as a + b i (rectangular form), real part first: `(1 + 2i)(3 - i)` is `5 + 5 * i`,
 *        `exp(i * pi / 3)` is `1 / 2 + sqrt(3) / 2 * i`, and a real result has no i at all.
 * @param steps if not null, the identities used are recorded here (Euler's formula, De Moivre's formula).
 * @throws std::invalid_argument if `complex_parts` can't split it.
 */
ExprPtr rectangular(const Expression& e, StepLog* steps = nullptr);

/**
 * @brief Euler's formula applied wherever it fits: each `exp(u)` (or `e^u`) whose exponent has an imaginary part,
 *        u = a + b i, becomes e^a (cos b + i sin b). The rest of the expression is left as it is.
 *
 * `exp(i * x)` becomes `cos(x) + sin(x) * i`, and `exp(1 + i * t)` becomes `e * (cos(t) + sin(t) * i)`.
 */
ExprPtr euler(const Expression& e);

/** @brief Whether the expression mentions the imaginary unit `i` (outside a binder that binds the name). */
bool has_imaginary_unit(const Expression& e);

} // namespace core
} // namespace cppmath
