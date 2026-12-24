#pragma once
#include "Operator.hpp"
#include <functional>
#include <map>
#include <set>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace cppmath {
namespace core {

/**
 * @brief A set of Operators: the vocabulary a term language is built from.
 *
 * The parser, printer and evaluator are all driven by a Signature, so adding
 * an operator is one `add()` call instead of a new class.
 *
 * Ownership: a Signature owns its Operators at stable addresses. Expressions
 * hold non-owning `const Operator*`, so the Signature **must outlive every
 * Expression built from it**. `standard()` returns a function-local static
 * and is always safe. Expressions from different Signatures compare operators
 * by *name*, not address.
 */
class Signature {
public:
    /// An empty signature.
    Signature() = default;
    Signature(const Signature&) = delete;            // Operator addresses are handed out; no copies
    Signature& operator=(const Signature&) = delete;
    /** @brief Moving is allowed and safe: Operators live on the heap, so their addresses survive the move. */
    Signature(Signature&&) = default;
    /** @brief Move assignment; see the move constructor. */
    Signature& operator=(Signature&&) = default;

    /**
     * @brief Register an operator and return the stored copy.
     *
     * Several operators may share a symbol and notation (**overloads**) if their argument sorts differ:
     * `=` compares Reals, Bools or Sets. Overloads have distinct names. Because the parser must know how
     * a symbol groups before it has read the operands, overloads of an Infix, Prefix or Postfix symbol share
     * precedence and associativity, and overloads of a binder share operand count and bound sort.
     * @throws std::invalid_argument if the name is taken, the symbol is an alias, an overload with the same
     *         argument sorts exists, or the overload disagrees with the existing ones as described.
     */
    const Operator& add(Operator op);

    /** @brief Add copies of all of `other`'s operators and aliases, and the atoms it lets binders bind. @throws std::invalid_argument as for `add` and `add_alias`. */
    void extend(const Signature& other);

    /** @brief Lookup by canonical name; nullptr if absent. */
    const Operator* find(const std::string& name) const;
    /** @brief Lookup by canonical name; throws std::out_of_range if absent. */
    const Operator& get(const std::string& name) const;

    // The find_* lookups return the first operator registered with the symbol, which is enough to know how it
    // is written. To choose between overloads, use resolve().

    /// Infix operator written `symbol`, or nullptr.
    const Operator* find_infix(const std::string& symbol) const { return find_symbol(Notation::Infix, symbol); }
    /// Prefix operator written `symbol`, or nullptr.
    const Operator* find_prefix(const std::string& symbol) const { return find_symbol(Notation::Prefix, symbol); }
    /// Postfix operator written `symbol`, or nullptr.
    const Operator* find_postfix(const std::string& symbol) const { return find_symbol(Notation::Postfix, symbol); }
    /// The set-builder operator, or nullptr.
    const Operator* find_set_builder() const { return find_symbol(Notation::SetBuilder, "{|}"); }
    /// Function-call operator named `symbol`, or nullptr.
    const Operator* find_function(const std::string& symbol) const { return find_symbol(Notation::FunctionCall, symbol); }
    /// Atom (nullary constant) written `symbol`, or nullptr.
    const Operator* find_atom(const std::string& symbol) const { return find_symbol(Notation::Atom, symbol); }
    /// Binder written `symbol` (e.g. "sum"), or nullptr.
    const Operator* find_binder(const std::string& symbol) const { return find_symbol(Notation::Binder, symbol); }
    /// Bracket operator with these delimiters (e.g. '[' and ')' for `[a, b)`), or nullptr.
    const Operator* find_bracket(char open, char close) const {
        return find_symbol(Notation::Bracket, std::string{open, close});
    }

    /** @brief All operators written `symbol` (or aliased to it) with this notation, in registration order. */
    std::vector<const Operator*> overloads(Notation notation, const std::string& symbol) const;

    /// Restricts which overloads `resolve` considers.
    using OverloadFilter = std::function<bool(const Operator&)>;

    /**
     * @brief The overload of `symbol` that accepts arguments of these sorts.
     *
     * If several do, the one matching fewest arguments through the wildcard `Any` wins. A symbol with a
     * single overload is returned even if it doesn't fit, so that building the node reports exactly what is wrong.
     * @param notation how the operator is written.
     * @param symbol   its symbol or an alias of it.
     * @param sorts    the sorts of the arguments.
     * @param filter   if given, only overloads it accepts are considered.
     * @throws std::invalid_argument if there is no such operator, no overload fits, or several fit equally well.
     */
    const Operator& resolve(Notation notation, const std::string& symbol, const std::vector<Sort>& sorts,
                            const OverloadFilter& filter = OverloadFilter()) const;

    /**
     * @brief Let `alias` be read as the symbol of the operator called `op_name` (all its overloads).
     *
     * Aliases only affect reading: text is always printed with the operator's own symbol.
     * The standard signature uses them for Unicode and ASCII spellings (`∈` for `in`, `≤` for `<=`).
     * @throws std::invalid_argument if the operator is unknown, or `alias` is already used with the
     *         same notation. Not allowed for Bracket operators.
     */
    void add_alias(const std::string& alias, const std::string& op_name);

    /**
     * @brief Whether `word` has a fixed meaning to the parser, so it cannot be a variable name.
     *
     * True for atoms, functions and binders, and for operators written as words (`and`, `in`, `U`):
     * `Variable("sin")` would print as `sin`, which parses as a function. Aliases count too.
     */
    bool is_reserved_word(const std::string& word) const;

    /**
     * @brief Let a binder bind the atom `atom`, so that inside its body the name means the bound variable.
     *
     * The standard signature allows it for `i`: free, `i` is the imaginary unit, but `sum(i, 1, n, i^2)` still sums
     * over an index i. @throws std::invalid_argument if there is no such atom.
     */
    void allow_binding(const std::string& atom);

    /** @brief Whether `word` may name a variable bound by a binder: not reserved, or an atom allowed by `allow_binding`. */
    bool is_bindable(const std::string& word) const;

    /**
     * @brief Symbols (aliases included) of the Infix, Prefix, Postfix, Atom and Binder operators that the lexer must
     *        match as operator tokens. Word-like symbols are excluded: they lex as identifiers.
     */
    std::vector<std::string> operator_symbols() const;

    /// Number of operators.
    std::size_t size() const { return ops_.size(); }

    /**
     * @brief The built-in vocabulary: reals, truth values, sets and functions.
     *
     * The full table, with precedences, is in docs/architecture/core.md.
     * -x^2 means -(x^2), and 2^3^2 means 2^(3^2).
     */
    static const Signature& standard();

private:
    const Operator* find_symbol(Notation n, const std::string& symbol) const;

    std::vector<std::unique_ptr<Operator>> ops_;
    std::map<std::string, const Operator*> by_name_;
    std::map<std::pair<Notation, std::string>, std::vector<const Operator*>> by_symbol_;
    std::map<std::pair<Notation, std::string>, std::string> aliases_;  // (notation, alias) -> symbol
    std::set<std::string> bindable_atoms_;                              // atoms a binder may shadow (i)
};

} // namespace core
} // namespace cppmath
