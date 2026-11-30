#pragma once
#include "cppmath/core/Environment.hpp"
#include "cppmath/core/Evaluate.hpp"
#include "cppmath/core/Expression.hpp"
#include "cppmath/core/Interpretation.hpp"
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace cppmath {
namespace category {

/**
 * @brief An object of the syntactic category: a list of distinct typed variables, such as (x : Real, A : Set).
 *
 * Two contexts are the same object when they list the same sorts in the same order; the names are only labels.
 */
class Context {
public:
    /// A variable name with its sort.
    using Entry = std::pair<std::string, core::Sort>;

    /** @brief The context listing these variables. @throws std::invalid_argument if a name is repeated or is not an identifier. */
    explicit Context(std::vector<Entry> variables = {});

    /// The variables, in order.
    const std::vector<Entry>& variables() const { return variables_; }
    /// Number of variables.
    std::size_t size() const { return variables_.size(); }
    /** @brief Same sorts in the same order. */
    bool operator==(const Context& o) const;
    /// Different sorts.
    bool operator!=(const Context& o) const { return !(*this == o); }

private:
    std::vector<Entry> variables_;
};

/**
 * @brief A morphism of the syntactic category: one expression over the source's variables per variable of the target.
 *
 * For example (x, y) -> (s, p) given by (x + y, x * y). This is the category in which core's substitution is
 * composition (a Lawvere theory, in its many-sorted form): identity and associativity hold up to renaming of bound
 * variables, and finite products are concatenated contexts. An `Interpretation` gives a functor from it to
 * sets and functions; see `evaluate`.
 *
 * Invariant: there is one term per target variable, of its sort, with no free variables outside the source.
 */
class Morphism {
public:
    /** @brief The morphism with these terms. @throws std::invalid_argument if the invariant fails, or a term is null. */
    Morphism(Context source, Context target, std::vector<core::ExprPtr> terms);
    /** @brief Deep copy. */
    Morphism(const Morphism& o);
    /** @brief Deep copy. */
    Morphism& operator=(const Morphism& o);
    /// Move.
    Morphism(Morphism&&) = default;
    /// Move.
    Morphism& operator=(Morphism&&) = default;

    /** @brief The identity: each variable stands for itself. */
    static Morphism identity(const Context& context);

    /// The context the terms are written over.
    const Context& source() const { return source_; }
    /// The context the terms give values for.
    const Context& target() const { return target_; }
    /// One term per target variable (never null).
    const std::vector<core::ExprPtr>& terms() const { return terms_; }

    /**
     * @brief Same morphism: equal objects, and equal terms once the source variables are given the same names.
     */
    bool equals(const Morphism& o) const;

    /** @brief e.g. `(x, y) -> ((x + y), (x * y))`. */
    std::string toString() const;

private:
    Context source_, target_;
    std::vector<core::ExprPtr> terms_;
};

/**
 * @brief The composite "g after f": f's terms substituted for g's variables.
 * @throws std::invalid_argument if f's target is not g's source.
 */
Morphism compose(const Morphism& g, const Morphism& f);

/**
 * @brief The function an interpretation makes of a morphism, applied to values for the source's variables.
 *
 * This is a functor: it sends the identity to the identity function, and
 * `evaluate(compose(g, f), i, v)` is `evaluate(g, i, evaluate(f, i, v))`.
 * @throws std::invalid_argument if the number of values is wrong. @throws what `core::evaluate` throws.
 */
template <class Carrier>
std::vector<Carrier> evaluate(const Morphism& m, const core::Interpretation<Carrier>& interp, const std::vector<Carrier>& values) {
    if (values.size() != m.source().size()) throw std::invalid_argument("Morphism: wrong number of values");
    core::Environment<Carrier> env;
    for (std::size_t i = 0; i < values.size(); ++i) env.bind(m.source().variables()[i].first, values[i]);
    std::vector<Carrier> out;
    for (const auto& term : m.terms()) out.push_back(core::evaluate<Carrier>(*term, interp, env));
    return out;
}

/** @brief The product of two objects: b's variables after a's, renamed where they clash. */
Context product(const Context& a, const Context& b);
/** @brief The projection product(a, b) -> a. */
Morphism first(const Context& a, const Context& b);
/** @brief The projection product(a, b) -> b. */
Morphism second(const Context& a, const Context& b);
/**
 * @brief The unique morphism into product(target of f, target of g) whose projections are f and g.
 * @throws std::invalid_argument if the sources differ.
 */
Morphism pair(const Morphism& f, const Morphism& g);

} // namespace category
} // namespace cppmath
