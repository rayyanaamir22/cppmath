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
    Parametric,  ///< infinitely many, given by `in_terms` with the `free` variables arbitrary
    Cases,       ///< depends on parameters: one answer per condition, in `cases`
    Condition    ///< the values where `condition` holds (an inequality, left unsolved)
};

/** @brief The value of one variable in one solution. */
struct Value {
    ExprRef exact;              ///< the exact value as an expression (`sqrt(2)`, `(1 / 3)`), or null if only numeric
    double numeric = 0;         ///< its numerical value; for a family, its value at k = 0; NaN if it depends on parameters
    unsigned multiplicity = 1;  ///< how often the root is repeated (one-variable equations)
    /// Whether the value is exact.
    bool is_exact() const { return exact != nullptr; }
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
    std::vector<Point> points;               ///< for Finite: the solutions, by increasing value of the first unknown
    std::vector<std::string> free;           ///< for Parametric: the variables that can take any value
    std::map<std::string, ExprRef> in_terms; ///< for Parametric: every other unknown, in terms of the free ones
    std::vector<Branch> cases;               ///< for Cases: the answer under each condition on the parameters
    ExprRef condition;                       ///< for Condition: the solutions are where it holds
    std::vector<std::string> integers;       ///< names in the values that range over the integers (`k` in `x = 2k`)
    std::string method;                      ///< how the solver found them, e.g. "exact: factored over Q"
    std::vector<std::string> notes;          ///< caveats, e.g. that a numerical search can miss roots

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
};

} // namespace solve
} // namespace cppmath
