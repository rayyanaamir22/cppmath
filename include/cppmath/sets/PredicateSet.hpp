#pragma once
#include "cppmath/sets/Set.hpp"
#include <functional>
#include <memory>
#include <string>

namespace cppmath {
namespace sets {

/**
 * @brief {x in domain | predicate(x)}: the elements of a set that satisfy a condition.
 *
 * Only membership can be decided, one point at a time; the elements can't be listed, so `normalize` and
 * the operations built on it refuse it. The predicate must be safe to call for as long as the set lives.
 * `equals` can't compare predicates, so it holds only between copies of the same PredicateSet.
 */
class PredicateSet : public Set {
public:
    /// Decides membership for points of the domain.
    using Predicate = std::function<bool(double)>;

    /**
     * @param domain    the set to select from. @throws std::invalid_argument if null.
     * @param predicate the condition.
     * @param text      what `toString()` returns.
     */
    PredicateSet(std::shared_ptr<const Set> domain, Predicate predicate, std::string text);

    bool contains(double value) const override;
    std::unique_ptr<Set> set_union(const Set& other) const override;
    std::unique_ptr<Set> intersect(const Set& other) const override;
    std::unique_ptr<Set> complement() const override;
    std::string toString() const override { return text_; }
    std::unique_ptr<Set> clone() const override;
    bool equals(const Set& other) const override;

private:
    std::shared_ptr<const Set> domain_;
    std::shared_ptr<const Predicate> predicate_;   // shared by copies, which is how equals recognises them
    std::string text_;
};

} // namespace sets
} // namespace cppmath
