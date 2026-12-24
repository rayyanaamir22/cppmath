#pragma once
#include "cppmath/solve/problem.hpp"
#include <complex>
#include <map>
#include <string>
#include <vector>

namespace cppmath {
namespace solve {

/** @brief What kind of answer a set of equations has. */
enum class Kind {
    None,        ///< proven to have no solution (in the reals)
    Finite,      ///< the solutions listed in `points` (when found numerically, possibly not all of them: see `notes`)
    All,         ///< every value of the variables is a solution
    Parametric,  ///< infinitely many, given by `in_terms` with the `free` variables arbitrary
    Cases,       ///< depends on parameters: one answer per condition, in `cases`
    Condition    ///< the values where `condition` holds (an inequality, left unsolved)
};

/** @brief The value of one variable in one solution. */
struct Value {
    ExprRef exact;              ///< the exact value as an expression (`sqrt(2)`, `(1 / 3)`), or null if only numeric
    double numeric = 0;         ///< its numerical value (the real part); for a family, its value at k = 0; NaN if it depends on parameters
    double imaginary = 0;       ///< the imaginary part, nonzero only for a complex solution (`Domain::Complex`); NaN if it depends on parameters
    unsigned multiplicity = 1;  ///< how often the root is repeated (one-variable equations)
    /// Whether the value is exact.
    bool is_exact() const { return exact != nullptr; }
    /// Whether it is a non-real complex number.
    bool is_complex() const { return imaginary != 0; }
};

/**
 * @brief A non-real root of a polynomial equation, re ± im·i.
 *
 * The solver works over the reals, so these are not solutions; they are reported because the Fundamental Theorem of
 * Algebra says a polynomial of degree n has n complex roots counted with multiplicity, and these are the ones that
 * are missing from the real answer.
 */
struct ComplexValue {
    ExprRef real;                  ///< the exact real part, or null if only numeric
    ExprRef imag;                  ///< the exact size of the imaginary part, |im| > 0, or null if only numeric
    std::complex<double> numeric;  ///< the value; the sign of its imaginary part is the sign of im
    unsigned multiplicity = 1;     ///< how often the root is repeated
    /// Whether the value is exact.
    bool is_exact() const { return real != nullptr && imag != nullptr; }
    /** @brief e.g. `x = -1 + 2i`, `x = 1/2 - sqrt(3)/2 i`, `x ≈ 0.5 + 0.866025403784i`. */
    std::string toString(const std::string& var) const;
    /** @brief The same in LaTeX: `x = -1 + 2i`, `x = \frac{1}{2} - \frac{\sqrt{3}}{2}\,i`. */
    std::string toLatex(const std::string& var) const;
    /** @brief The root as a solution: `re + im * i` as an exact expression when it is exact, with both parts. */
    Value value() const;
};

/** @brief One solution: a value for each variable. */
struct Point {
    std::map<std::string, Value> values;  ///< by variable name
};

struct SolutionSet;

/** @brief One case of an answer that depends on parameters: where it applies, and the answer there. */
struct Branch {
    ExprRef condition;                         ///< a condition on the parameters, e.g. `a > 0 and a != 1`
    std::shared_ptr<const SolutionSet> answer; ///< the solutions under it
};

/**
 * @brief The solutions of a set of equations, with how they were found.
 *
 * Exact values are core expressions, so they can be printed, evaluated, or substituted back into the equations.
 */
struct SolutionSet {
    Kind kind = Kind::None;                  ///< what kind of answer
    std::vector<std::string> variables;      ///< the unknowns, in order
    std::vector<Point> points;               ///< for Finite: the solutions, by increasing value of the first unknown; complex ones (Domain::Complex) come after the real ones
    std::vector<std::string> free;           ///< for Parametric: the variables that can take any value
    std::map<std::string, ExprRef> in_terms; ///< for Parametric: every other unknown, in terms of the free ones
    std::vector<Branch> cases;               ///< for Cases: the answer under each condition on the parameters
    ExprRef condition;                       ///< for Condition: the solutions are where it holds
    std::vector<std::string> integers;       ///< names in the values that range over the integers (`k` in `x = 2k`)
    std::string method;                      ///< how the solver found them, e.g. "exact: factored over Q"
    std::vector<std::string> notes;          ///< caveats, e.g. that a numerical search can miss roots
    std::vector<ComplexValue> complex;       ///< for one polynomial equation: its non-real roots, by real part, then imaginary

    /// Whether every listed value is exact.
    bool is_exact() const;
    /**
     * @brief For people: `x = -sqrt(2) or x = sqrt(2)`, `x ≈ 0.739085`, `no solution`, `y free; x = 1 - 2*y`,
     *        `x = 2*k (k an integer)`, `if a = 1: every x; if a != 1: x = 0`.
     */
    std::string toString() const;
    /** @brief The same in LaTeX: `x = \frac{1 - \sqrt{5}}{2} \quad\text{or}\quad x = …`, `x \approx 0.739085133215`,
     *  `x = 2k,\ k \in \mathbb{Z}`, and cases as `\begin{cases} … \end{cases}`. */
    std::string toLatex() const;
    /** @brief The non-real roots for people: `x = -2i or x = 2i`; empty if there are none. */
    std::string complexToString() const;
    /** @brief The same in LaTeX: `x = -2i \quad\text{or}\quad x = 2i`. */
    std::string complexToLatex() const;
};

} // namespace solve
} // namespace cppmath
