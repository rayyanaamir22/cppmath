#pragma once
#include "cppmath/core/Expression.hpp"
#include "cppmath/core/Match.hpp"
#include <functional>
#include <map>
#include <string>
#include <vector>

namespace cppmath {
namespace solve {

/**
 * @brief Where one parameter of an identity can lie: the cells its cases are tabulated over.
 *
 * A **real** axis is cut by integer breakpoints into points and open intervals: breakpoints {-1, 0, 1} give the
 * 7 cells (-inf, -1), -1, (-1, 0), 0, (0, 1), 1, (1, inf), numbered in that order. A **parity** axis has two cells,
 * even (0) and odd (1), for an integer exponent.
 */
struct Axis {
    /// The kind of axis.
    enum class Type {
        Real,   ///< cells cut by breakpoints
        Parity  ///< even or odd
    };
    std::string parameter;              ///< the pattern variable this axis is for
    Type type = Type::Real;             ///< real or parity
    std::vector<long long> breakpoints; ///< for Real: increasing

    /** @brief A real axis. @throws std::invalid_argument if the breakpoints are not increasing. */
    static Axis real(std::string parameter, std::vector<long long> breakpoints);
    /** @brief A parity axis (the parameter must be an integer). */
    static Axis parity(std::string parameter);

    /// Number of cells: 2 * breakpoints + 1 for a real axis, 2 for parity.
    std::size_t cells() const;
    /** @brief Values that represent a cell: the point itself, or three points of an interval (two inside, one near
     *  an end), which is how a missing breakpoint is caught. */
    std::vector<double> samples(std::size_t cell) const;
    /**
     * @brief For a real axis: the cell of a value, given how it compares with each breakpoint.
     * @param compare returns the sign of (value − breakpoint): negative, 0 or positive. The caller decides how exactly
     *        (with exact rationals when it can).
     */
    std::size_t locate(const std::function<int(long long breakpoint)>& compare) const;
    /** @brief For a parity axis: the cell of an integer (0 even, 1 odd). */
    std::size_t locate_parity(long long n) const;
    /** @brief How a cell reads: `(-1, 0)`, `= 1`, `even`. */
    std::string describe(std::size_t cell) const;
};

/** @brief What a case of an identity concludes. Texts are LaTeX over the pattern's variables. */
struct Outcome {
    /// The kind of conclusion.
    enum class Kind {
        Solve,     ///< `text` is equations `u = …`, alternatives joined by `\lor`, each solved further
        All,       ///< every value of the unknown (where `require` holds)
        None,      ///< no solution
        Where,     ///< the solutions are where the condition `text` holds; left unsolved
        Unhandled  ///< not handled; `text` says why
    };
    Kind kind = Kind::None;  ///< the kind
    std::string text;        ///< see Kind
    std::string require;     ///< optional condition every solution must meet, e.g. `u > 0` (empty: none)

    /// Equations to solve further, e.g. `"u = 0 \\lor u = -b"`; `require` filters the solutions.
    static Outcome solve(std::string equations, std::string require = "");
    /// Every value (where `require` holds).
    static Outcome all(std::string require = "");
    /// No solution.
    static Outcome none();
    /// The solutions are where `condition` holds.
    static Outcome where(std::string condition);
    /// Not handled, for `reason`.
    static Outcome unhandled(std::string reason);
};

/** @brief One case of an identity: a condition on the parameters (LaTeX; empty means always) and what follows. */
struct IdentityCase {
    std::string condition;  ///< e.g. `a > 0 \land a \ne 1`; empty for "always"
    Outcome outcome;        ///< what follows
};

/**
 * @brief An identity as written: a pattern equation, the axes of its parameters, and its cases.
 *
 * Pattern variables follow the slot convention: `u` and `v` contain the unknown, `n` is a positive integer literal,
 * `k` is reserved for the integer of a periodic family, and every other letter is free of the unknown.
 * @code
 *   {"power equals one", "a^{u} = 1", {Axis::real("a", {-1, 0, 1})},
 *    {{"a > 0 \\land a \\ne 1", Outcome::solve("u = 0")}, {"a = 1", Outcome::all()}, ...}}
 * @endcode
 */
struct IdentitySource {
    std::string name;                 ///< a short name, reported in the solver's `method`
    std::string pattern;              ///< the equation, in LaTeX
    std::vector<Axis> axes;           ///< one per parameter the cases depend on
    std::vector<IdentityCase> cases;  ///< exhaustive and disjoint over the axes' cells
    std::string explanation;          ///< one sentence for step-by-step answers, e.g. "Subtract c from both sides"
};

/**
 * @brief A compiled identity: its pattern parsed, and a table giving the case that holds in every cell.
 *
 * The table is the product of the axes, like a Cayley table: cell (i, j) for axes a and b. It is computed once, when
 * the identity is compiled, by evaluating every case's condition at every cell's samples. Compiling fails unless
 * exactly one case holds throughout each cell, so the cases are proven exhaustive and disjoint over the cells.
 */
class Identity {
public:
    /**
     * @brief Parses and tabulates `source`.
     * @throws std::logic_error naming the identity and the cell, if a cell has no case, two cases, or a case that
     *         changes inside it (a missing breakpoint); core::parse::ParseError for malformed LaTeX.
     */
    explicit Identity(IdentitySource source);

    /// The identity as written.
    const IdentitySource& source() const { return source_; }
    /// The pattern's left side.
    const core::Expression& lhs() const { return *lhs_; }
    /// The pattern's right side.
    const core::Expression& rhs() const { return *rhs_; }
    /// Number of cases.
    std::size_t case_count() const { return source_.cases.size(); }
    /// The parsed condition of case `i`, or nullptr if it always holds.
    const core::Expression* condition(std::size_t i) const { return conditions_[i].get(); }
    /// The parsed text of case `i`'s outcome (the equations of Solve, the condition of Where), or nullptr.
    const core::Expression* outcome(std::size_t i) const { return outcomes_[i].get(); }
    /// The parsed `require` of case `i`'s outcome, or nullptr.
    const core::Expression* requirement(std::size_t i) const { return requirements_[i].get(); }
    /// Number of cells: the product of the axes' cells.
    std::size_t cell_count() const { return table_.size(); }
    /** @brief The cell with these coordinates, one per axis. @throws std::out_of_range for a bad coordinate. */
    std::size_t cell(const std::vector<std::size_t>& coordinates) const;
    /// The coordinates of a cell, one per axis.
    std::vector<std::size_t> coordinates(std::size_t cell) const;
    /// The case that holds in a cell: a table lookup.
    std::size_t case_at(std::size_t cell) const { return table_.at(cell); }

    /**
     * @brief Matches `lhs = rhs` against the pattern, with the slot convention for the unknown `var`.
     * @return the bindings (pointing into lhs and rhs), or nothing.
     */
    std::optional<core::Bindings> match(const core::Expression& lhs, const core::Expression& rhs,
                                        const std::string& var) const;

private:
    IdentitySource source_;
    core::ExprPtr pattern_;   // owns lhs_ and rhs_
    const core::Expression* lhs_ = nullptr;
    const core::Expression* rhs_ = nullptr;
    std::vector<core::ExprPtr> conditions_, outcomes_, requirements_;
    std::vector<std::size_t> table_;
};

/**
 * @brief Identities compiled once, and indexed by the operator at the head of their left side.
 *
 * `candidates` looks only in the bucket for the subject's head (`pow`, `abs`, `sin`, …), in the order the
 * identities were given, so a more specific pattern listed first (`a^{u} = 1`) wins over a general one (`a^{u} = b`).
 * (This first-level index is the simplest kind of discrimination net, the structure rewriting systems use to find
 * applicable rules without trying them all.)
 */
class RuleBook {
public:
    /** @brief Compiles every identity. @throws std::logic_error or ParseError as `Identity`. */
    explicit RuleBook(const std::vector<IdentitySource>& sources);
    /// Every identity, in order.
    const std::vector<Identity>& all() const { return identities_; }
    /// The identities whose left side has the same head as `lhs`, in order.
    std::vector<const Identity*> candidates(const core::Expression& lhs) const;

private:
    std::vector<Identity> identities_;
    std::map<std::string, std::vector<std::size_t>> by_head_;
};

/** @brief The identities the solver uses, as written: the identities proper first, then the isolation moves
 *  (`u + c = b`, …), which are the most general patterns and so come last in each bucket. */
const std::vector<IdentitySource>& standard_identities();

/** @brief `standard_identities()`, compiled and checked on first use. */
const RuleBook& identities();

} // namespace solve
} // namespace cppmath
