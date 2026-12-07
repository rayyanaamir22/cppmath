#pragma once
#include "cppmath/linalg/matrix.hpp"

/**
 * @brief Functions of a square matrix: the exponential, the principal square root and the principal logarithm.
 *
 * f(A) is defined by the power series (exp) or as the inverse of one (log, sqrt); for a diagonalisable A = V D V⁻¹ it
 * is V f(D) V⁻¹. None of them is computed entrywise: exp([[0, 1], [0, 0]]) is [[1, 1], [0, 1]], not [[1, e], [1, 1]].
 *
 * Uses: exp(tA) solves x' = Ax (x(t) = exp(tA) x(0)), and maps a Lie algebra to its matrix Lie group (exp of a
 * skew-symmetric matrix is a rotation); log goes back.
 */
namespace cppmath {
namespace linalg {

/**
 * @brief exp(A) = I + A + A²/2! + ..., by scaling and squaring with a [6/6] Padé approximant (Golub & Van Loan,
 *        Algorithm 11.3.1).
 *
 * The Taylor series converges for every A but needs many terms, and suffers cancellation, when ‖A‖ is large. So A is
 * scaled by 2⁻ˢ until ‖A / 2ˢ‖∞ ≤ 1/2, the exponential of the small matrix is approximated by a rational function
 * D⁻¹N (accurate to about 3·10⁻¹⁶ there), and the result squared s times: exp(A) = exp(A / 2ˢ)^(2ˢ).
 * @throws std::invalid_argument if `a` is empty or not square.
 */
Matrix<double> expm(const Matrix<double>& a);

/**
 * @brief The principal square root: the X with X² = A whose eigenvalues have positive real part, by the
 *        Denman–Beavers iteration Y ← (Y + Z⁻¹)/2, Z ← (Z + Y⁻¹)/2 from Y = A, Z = I (Y → A^{1/2}, Z → A^{−1/2},
 *        quadratically).
 * @throws std::invalid_argument if `a` is empty or not square; std::domain_error if A has an eigenvalue on the closed
 *         negative real axis (then no real principal square root exists), or the iteration doesn't converge.
 */
Matrix<double> sqrtm(const Matrix<double>& a);

/**
 * @brief The principal logarithm: the X with exp(X) = A whose eigenvalues have imaginary parts in (−π, π), by
 *        inverse scaling and squaring.
 *
 * Square roots are taken k times, until A^{1/2ᵏ} = I + E with ‖E‖ ≤ 1/4. Then log(I + E) = ∫₀¹ E (I + tE)⁻¹ dt is
 * computed by 8-point Gauss–Legendre quadrature (which is exactly the [8/8] Padé approximant of log(1 + x)), and
 * log A = 2ᵏ log(I + E).
 * @throws std::invalid_argument if `a` is empty or not square; std::domain_error if A has an eigenvalue on the closed
 *         negative real axis (0, or negative reals: then no real principal logarithm exists).
 */
Matrix<double> logm(const Matrix<double>& a);

} // namespace linalg
} // namespace cppmath
