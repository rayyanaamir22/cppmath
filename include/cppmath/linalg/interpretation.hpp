#pragma once
#include "cppmath/core/Interpretation.hpp"
#include "cppmath/core/Signature.hpp"
#include "cppmath/core/ValueInterpretation.hpp"
#include "cppmath/linalg/matrix.hpp"
#include "cppmath/linalg/vector.hpp"

/**
 * @brief Vectors and matrices in core expressions: `[[1, 2], [3, 4]] * vec(x, 1)`.
 */
namespace cppmath {
namespace linalg {

/// The sort of vectors in expressions.
core::Sort vector_sort();
/// The sort of matrices in expressions.
core::Sort matrix_sort();

/**
 * @brief The standard vocabulary plus vectors and matrices.
 *
 *  - **Literals:** `vec(1, 2, 3)` and `[[1, 2], [3, 4]]` (entries are Real expressions). A row `[1, 2]` exists only
 *    inside a matrix literal; alone, that text is an interval.
 *  - **Overloads:** `+ -` on vectors and on matrices, unary `-`, `*` for scalar, matrix-vector and matrix products,
 *    `/` by a scalar, `=` and `!=`.
 *  - **Functions:** `dot(u, v)`, `cross(u, v)`, `norm(v)`, `transpose(A)`, and through `decomposition.hpp`
 *    `det(A)`, `inverse(A)` and `solve(A, b)` (the x with A x = b).
 *  - **Matrix functions:** `exp(A)`, `log(A)` and `sqrt(A)` on a matrix are `expm`, `logm` and `sqrtm` from
 *    `matrix_functions.hpp` (not entrywise).
 *
 * Pass it to `core::parse::Parser`, and declare vector and matrix variables with `vector_sort()` and `matrix_sort()`.
 */
const core::Signature& signature();

/**
 * @brief The meaning of `signature()` over `core::Value`, extending `core::value_interpretation()`.
 *
 * Dimension mismatches, ragged matrix literals and division by zero throw `std::invalid_argument`; `inverse` and
 * `solve` of a singular matrix, and `log` or `sqrt` of a matrix with an eigenvalue on the closed negative real axis,
 * throw `std::domain_error`.
 */
const core::Interpretation<core::Value>& interpretation();

/** @brief Evaluate an expression that may contain vectors and matrices. @throws as `core::evaluate_value`. */
core::Value evaluate_linear(const core::Expression& expr,
                            const core::Environment<core::Value>& env = core::Environment<core::Value>());

/** @brief A vector as an expression value. */
core::Value vector_value(Vector v);
/** @brief A matrix as an expression value. */
core::Value matrix_value(Matrix<double> m);
/** @brief The vector held by a value. @throws std::invalid_argument if it isn't one. */
const Vector& as_vector(const core::Value& value);
/** @brief The matrix held by a value. @throws std::invalid_argument if it isn't one. */
const Matrix<double>& as_matrix(const core::Value& value);

} // namespace linalg
} // namespace cppmath
