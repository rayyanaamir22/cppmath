#pragma once
#include "cppmath/core/Expression.hpp"
#include <cstddef>
#include <string>
#include <vector>

namespace cppmath {
namespace core {

/**
 * @brief One step of a worked solution: what was done, why, and the result, with finer steps nested under it.
 *
 * `latex` is the expression or equation after the step (typeset by a GUI with KaTeX); `title` says what was done
 * ("Factor the left side"); `detail` is an optional sentence saying why or how. Titles and details are plain text,
 * except that maths in them is written in LaTeX between `$` signs ("Divide both sides by $3$"), the inline-math
 * convention of KaTeX's auto-render; a terminal shows the `$` as they are.
 */
struct Step {
    std::string title;            ///< what was done, e.g. "Use the quadratic formula"
    std::string latex;            ///< the result of the step, in LaTeX (may be empty)
    std::string detail;           ///< an optional explanation, in plain text
    std::vector<Step> substeps;   ///< finer steps, shown collapsed under this one
};

/**
 * @brief Records the steps of a computation as a tree, for step-by-step answers.
 *
 * Instrumented functions take a `StepLog*` that defaults to null: recording is opt-in, and costs nothing when off.
 * `add` appends a step at the current level; `open` appends one and descends into it, so later steps nest under it
 * until the matching `close` (or the end of a `Group`'s scope).
 *
 * A solver that tries a method and backs out when it fails takes a `checkpoint()` first and `rollback`s to it, so
 * the abandoned attempt leaves no steps behind.
 *
 * Invariant: the open path is a chain of last children, from the top level down (only the innermost list ever grows,
 * so the pointers to the enclosing lists stay valid).
 */
class StepLog {
public:
    StepLog() : open_{&steps_} {}
    StepLog(const StepLog&) = delete;              ///< not copyable: it holds pointers into itself
    StepLog& operator=(const StepLog&) = delete;   ///< not copyable

    /** @brief Appends a step at the current level. */
    void add(std::string title, std::string latex = "", std::string detail = "");
    /** @brief Appends a step and makes it the current level: later steps nest under it until `close`. */
    void open(std::string title, std::string latex = "", std::string detail = "");
    /** @brief Leaves the innermost open step. @throws std::logic_error if none is open. */
    void close();
    /** @brief Sets the result of the innermost open step (often known only after its sub-steps). @throws std::logic_error if none is open. */
    void set_result(std::string latex);

    /** @brief A position to come back to: the open depth and the number of steps at that level. */
    struct Checkpoint {
        std::size_t depth;   ///< how many levels were open
        std::size_t size;    ///< how many steps the innermost one had
    };
    /// The current position.
    Checkpoint checkpoint() const { return {open_.size(), open_.back()->size()}; }
    /** @brief Removes every step recorded since `c` and closes what was opened since. @throws std::logic_error if `c` is not an earlier position. */
    void rollback(const Checkpoint& c);

    /// The recorded steps, top level.
    const std::vector<Step>& steps() const { return steps_; }
    /// Whether nothing was recorded.
    bool empty() const { return steps_.empty(); }

    /**
     * @brief Opens a step for the lifetime of the object and closes it at the end of the scope (also on an
     *        exception). Does nothing for a null log, so instrumented code can write `StepLog::Group g(log, "...")`
     *        without testing the pointer.
     */
    class Group {
    public:
        /** @brief Opens `title` in `log`, if `log` is not null. */
        Group(StepLog* log, std::string title, std::string latex = "", std::string detail = "");
        ~Group();
        Group(const Group&) = delete;              ///< scoped: not copyable
        Group& operator=(const Group&) = delete;   ///< scoped: not copyable
        /** @brief Sets the group's result (see `StepLog::set_result`). */
        void result(std::string latex);

    private:
        StepLog* log_;
        std::size_t depth_;
    };

private:
    std::vector<Step> steps_;
    std::vector<std::vector<Step>*> open_;   // the lists being appended to: the top level, then each open step's substeps
};

/**
 * @brief LaTeX for a step: `core::latex`, with the brackets the printer puts around a negated product dropped where
 *        they don't change the meaning (`-\left(2x\right)` reads as `-2x`).
 *
 * The printer keeps those brackets so its output parses back to the same tree; steps are only read.
 */
std::string step_latex(const Expression& e);

/** @brief The clean-up `step_latex` does, on LaTeX already printed (an answer such as `SolutionSet::toLatex()`). */
std::string drop_negation_brackets(std::string latex);

/**
 * @brief The steps as an indented outline, for a terminal: one line per step (`title: latex`), its detail on the
 *        next line, sub-steps indented by two spaces per level.
 */
std::string to_text(const std::vector<Step>& steps, int indent = 0);

} // namespace core
} // namespace cppmath
