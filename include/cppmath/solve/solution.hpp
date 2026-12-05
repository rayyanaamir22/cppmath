#pragma once
#include "cppmath/solve/problem.hpp"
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
    Parametric   ///< infinitely many, given by `in_terms` with the `free` variables arbitrary
};

/** @brief The value of one variable in one solution. */
struct Value {
    ExprRef exact;              ///< the exact value as an expression (`sqrt(2)`, `(1 / 3)`), or null if only numeric
    double numeric = 0;         ///< its numerical value (always set)
    unsigned multiplicity = 1;  ///< how often the root is repeated (one-variable equations)
    /// Whether the value is exact.
    bool is_exact() const { return exact != nullptr; }
};

/** @brief One solution: a value for each variable. */
struct Point {
    std::map<std::string, Value> values;  ///< by variable name
};

/**
 * @brief The solutions of a set of equations, with how they were found.
 *
 * Exact values are core expressions, so they can be printed, evaluated, or substituted back into the equations.
 */
struct SolutionSet {
    Kind kind = Kind::None;                  ///< what kind of answer
    std::vector<std::string> variables;      ///< the unknowns, in order
    std::vector<Point> points;               ///< for Finite: the solutions, by increasing value of the first unknown
    std::vector<std::string> free;           ///< for Parametric: the variables that can take any value
    std::map<std::string, ExprRef> in_terms; ///< for Parametric: every other unknown, in terms of the free ones
    std::string method;                      ///< how the solver found them, e.g. "exact: factored over Q"
    std::vector<std::string> notes;          ///< caveats, e.g. that a numerical search can miss roots

    /// Whether every listed value is exact.
    bool is_exact() const;
    /** @brief For people: `x = -sqrt(2) or x = sqrt(2)`, `x ≈ 0.739085`, `no solution`, `y free; x = 1 - 2*y`. */
    std::string toString() const;
    /** @brief The same in LaTeX: `x = \frac{1 - \sqrt{5}}{2} \quad\text{or}\quad x = …`, `x \approx 0.739085133215`. */
    std::string toLatex() const;
};

} // namespace solve
} // namespace cppmath
