#pragma once
#include "cppmath/core/Steps.hpp"
#include "cppmath/solve/problem.hpp"
#include "cppmath/solve/solution.hpp"
#include <string>
#include <vector>

namespace cppmath {
namespace solve {

/** @brief Where solutions are looked for. */
enum class Domain {
    Real,    ///< real numbers only; a polynomial's non-real roots are reported in `SolutionSet::complex`
    Complex  ///< complex numbers too, for polynomial equations: all n roots of a degree-n polynomial are solutions
};

/** @brief Choices for `solve`. */
struct SolveOptions {
    std::vector<std::string> variables;  ///< the unknowns; empty means every variable that appears
    double search_min = -100;            ///< for a numerical search: the interval of x to look in
    double search_max = 100;             ///< for a numerical search: the interval of x to look in
    int samples = 4000;                  ///< for a numerical search: how finely to look for sign changes
    Syntax syntax = Syntax::Auto;        ///< which syntax `solve(text)` and the assumptions are read in
    /// Conditions on the parameters, e.g. `"a > 0"`; a case of an identity that contradicts them is left out.
    std::vector<std::string> assumptions;
    /// Real (the default) or complex solutions. Complex solutions are found for polynomial equations (and quadratics with
    /// symbolic coefficients); other equations are solved over the reals, with a note.
    Domain domain = Domain::Real;
    /// If not null, the steps of the solution are recorded here (see `core::StepLog`); recording is off by default.
    core::StepLog* steps = nullptr;
};

/**
 * @brief Solves equations given as text: the entry point of the symbolic engine.
 *
 * Each equation is turned into f = lhs - rhs = 0 and the solver picks a method by the shape of f, preferring exact
 * answers:
 *  1. **Linear** in the unknowns (any number of equations): Gaussian elimination over exact rationals. The answer is
 *     unique, none, every value, or a family with free variables.
 *  2. **One polynomial equation with rational coefficients**: factored over ℚ (`algebra::factor_rational`). Linear and
 *     quadratic factors give exact roots, `(-b ± k sqrt(d)) / (2a)`; a pure power (`x^3 = 2`)
 *     gives exact n-th roots; any other factor of degree 3 or more gives numerical roots.
 *  3. **A rational equation with rational coefficients** (`1/x = 5`): denominators are cleared and the numerator solved
 *     as in 2; a root where a denominator of the original equation is 0 is left out, with a note.
 *  4. **Identities** (`sin(x) = 1/2`, `|x| = x`): the rule book isolates the unknown, case by case.
 *  5. **One square root** (`sqrt(x) = x - 2`), with polynomials otherwise: isolated and squared, and the roots of the
 *     resulting polynomial checked in the original, since squaring can add solutions.
 *  6. **A polynomial with other real coefficients** (`pi*x^2 = 1`): numerical roots (`algebra::real_roots`).
 *  7. **Any other equation in one unknown** (`cos(x) = x`): a numerical search for sign changes in
 *     [search_min, search_max], each refined by Brent's method. This can miss roots; `notes` says so.
 *
 * Solutions are real; complex roots of polynomials are mentioned in `notes`, not listed.
 * @code
 *   solve::solve("x^2 = 2").toString();             // "x = -sqrt(2) or x = sqrt(2)"
 *   solve::solve("2x + y = 1; x - y = 2").toString(); // "x = 1, y = -1"
 *   solve::solve("\\frac{1}{x} = 5").toLatex();      // "x = \\frac{1}{5}" (LaTeX in, LaTeX out)
 * @endcode
 * @throws core::parse::ParseError for malformed text.
 * @throws std::invalid_argument for something it can't solve: an inequality, a nonlinear system, a nonlinear
 *         equation in several unknowns, or a symbol that isn't one of the unknowns (a parameter); and for a
 *         differential equation (a derivative y' or diff(y, x)), which belongs to diffeq::solve_ode.
 */
SolutionSet solve(const std::string& text, const SolveOptions& options = {});

/** @brief Solves equations already parsed. @throws std::invalid_argument as the text version. */
SolutionSet solve(const std::vector<Equation>& equations, const SolveOptions& options = {});

} // namespace solve
} // namespace cppmath
