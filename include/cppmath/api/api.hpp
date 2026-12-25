#pragma once
#include "cppmath/core/Steps.hpp"
#include <string>
#include <vector>

/**
 * @brief One entry point to the symbolic engine for user interfaces: an operation on input text, answered with the
 *        result, how it was found, and the steps, as a struct or as JSON.
 *
 * Built for the web front end (`cppmath-ui`, which compiles cppmath to WebAssembly and calls `run_json`), and usable
 * from anywhere else that wants answers with their working.
 * @code
 *   api::run_json("solve", "x^2 - 5x + 6 = 0", "{}");
 *   // {"ok":true,"input_latex":"x^{2} - 5x + 6 = 0","answer_latex":"x = 2 \\quad\\text{or}\\quad x = 3",
 *   //  "method":"exact: factored over Q","notes":[],"steps":[{"title":"Factor","latex":"…","detail":"…","substeps":[]}, …],
 *   //  "error":""}
 * @endcode
 */
namespace cppmath {
namespace api {

/**
 * @brief The choices an operation can take. Every field is optional; operations ignore those they don't use.
 */
struct Options {
    std::string var;                       ///< the variable (derivative, integral, limit, taylor) or unknown (solve); empty: chosen
    std::string point;                     ///< limit and taylor: the point (LaTeX or plain, e.g. `0`, `\pi`, `\infty`); empty: 0
    std::string side;                      ///< limit: `left`, `right` or `both` (the default)
    std::string lower;                     ///< integral: the lower bound; with `upper`, a definite integral
    std::string upper;                     ///< integral: the upper bound
    unsigned order = 5;                    ///< taylor: the degree
    std::vector<std::string> assumptions;  ///< solve: conditions on parameters, e.g. `a > 0`
    std::string domain;                    ///< solve: `real` (the default) or `complex`, for all n roots of a polynomial
    /// How to read every text: `latex`, `plain`, or `auto` (the default), which takes text for LaTeX only if it has a
    /// command or a braced script. A front end that sends LaTeX should say so: `ax + b` is a·x + b in LaTeX, and the
    /// variable `ax` plus b in the plain syntax.
    std::string syntax;
};

/**
 * @brief Reads options from a flat JSON object: `{"var": "x", "order": 4, "assumptions": ["a > 0"]}`. Keys are the
 *        field names of `Options`; unknown keys are ignored. An empty string reads as no options.
 * @throws std::invalid_argument if the text isn't such an object (nested objects aren't accepted).
 */
Options parse_options(const std::string& json);

/** @brief The answer to one request. On failure only `ok` (false), `error` and possibly `input_latex` are set. */
struct Response {
    bool ok = false;                  ///< whether the operation succeeded
    std::string input_latex;          ///< the input as understood, in LaTeX (to show back to the user)
    std::string answer_latex;         ///< the answer, in LaTeX
    /// solve: the non-real roots of a polynomial equation, in LaTeX (`x = -2i \quad\text{or}\quad x = 2i`); empty if none.
    /// They are not solutions over the reals, but complete the count of roots (the fundamental theorem of algebra).
    std::string complex_latex;
    std::string method;               ///< how it was found, e.g. "exact: factored over Q"
    std::vector<std::string> notes;   ///< caveats
    std::vector<core::Step> steps;    ///< the working (see `core::Step`; titles and details may hold `$…$` inline maths)
    std::string error;                ///< why it failed, if it did

    /** @brief The response as a JSON object, with these field names; steps nest as `{title, latex, detail, substeps}`. */
    std::string toJson() const;
};

/// The operations `run` knows, in the order a user interface would offer them.
const std::vector<std::string>& operations();

/**
 * @brief Runs one operation on `input` (plain text such as `x^2 - 5x + 6 = 0`, or LaTeX such as
 *        `\frac{x+1}{x-2} = 3`, told apart by `Options::syntax`).
 *
 * | operation | input | answer |
 * |---|---|---|
 * | `solve` | equations, separated by `;` | the solution set (`solve::solve`), with steps |
 * | `simplify` | an expression | `core::simplify`, with like terms gathered |
 * | `derivative` | an expression | `calculus::differentiate`, with the rule at each step |
 * | `integral` | an expression | the antiderivative + C; or, with `lower` and `upper`, the definite integral |
 * | `limit` | an expression | `calculus::limit` at `point` from `side`, with L'Hôpital steps |
 * | `taylor` | an expression | `calculus::taylor` about `point` to degree `order` |
 * | `ode` | an ODE and its conditions, `;`-separated | `diffeq::solve_ode`, with the method's steps |
 * | `factor` | an integer | its prime factorisation (`number_theory::factorize`), one prime at a time |
 *
 * Never throws for bad input: a parse error, an unknown operation, or a problem the engine can't solve comes back
 * as `ok = false` with the message in `error`.
 */
Response run(const std::string& operation, const std::string& input, const Options& options = {});

/** @brief `run`, with the options as JSON and the response as JSON: the one function a WebAssembly build exposes. */
std::string run_json(const std::string& operation, const std::string& input, const std::string& options_json);

/** @brief `text` as a JSON string literal, quoted and escaped (`"a\"b\n"`). */
std::string json_string(const std::string& text);

} // namespace api
} // namespace cppmath
