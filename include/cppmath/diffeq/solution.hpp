#pragma once
#include "cppmath/diffeq/problem.hpp"
#include "cppmath/numerics/ode.hpp"
#include <optional>
#include <string>
#include <vector>

namespace cppmath {
namespace diffeq {

/** @brief The form of an answer. */
enum class Form {
    Explicit,  ///< y = f(x), in `branches` (more than one when a square root or the like gives several)
    Implicit,  ///< a relation F(x, y) = 0, in `relation`, that y satisfies
    Numeric    ///< a computed trajectory, in `trajectory`
};

/**
 * @brief The solution of a differential equation, with how it was found.
 *
 * A general solution has arbitrary constants, named C₁, C₂, ... and listed in `constants`; conditions fix them, and
 * then `constants` is empty.
 */
struct OdeSolution {
    Form form = Form::Explicit;                      ///< which of the fields below holds the answer
    std::string dependent;                           ///< y
    std::string independent;                         ///< x
    std::vector<ExprRef> branches;                   ///< for Explicit: y = each of these
    ExprRef relation;                                ///< for Implicit: an equation in x and y
    std::optional<numerics::Trajectory> trajectory;  ///< for Numeric: Y = (y, y', ...) at the steps
    std::vector<std::string> constants;              ///< the arbitrary constants still in the answer
    std::string method;                              ///< e.g. "linear, constant coefficients"
    std::vector<std::string> notes;                  ///< caveats: solutions a method can miss, and the like
    bool verified = false;  ///< the answer was substituted back into the equation and satisfied it

    /** @brief `y = C₁ * exp(-2 * x)`, `y ^ 2 = x ^ 2 + C₁` (implicit), or a short table for a numerical answer. */
    std::string toString() const;
    /** @brief The same in LaTeX. */
    std::string toLatex() const;
};

} // namespace diffeq
} // namespace cppmath
