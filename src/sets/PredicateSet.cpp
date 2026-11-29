#include "cppmath/sets/PredicateSet.hpp"
#include "cppmath/sets/IntersectionSet.hpp"
#include "cppmath/sets/UnionSet.hpp"
#include "cppmath/sets/UniversalSet.hpp"
#include <stdexcept>

namespace cppmath {
namespace sets {

PredicateSet::PredicateSet(std::shared_ptr<const Set> domain, Predicate predicate, std::string text)
    : domain_(std::move(domain)), predicate_(std::make_shared<const Predicate>(std::move(predicate))), text_(std::move(text)) {
    if (!domain_) throw std::invalid_argument("PredicateSet: the domain must not be null");
}

bool PredicateSet::contains(double value) const { return domain_->contains(value) && (*predicate_)(value); }

std::unique_ptr<Set> PredicateSet::set_union(const Set& other) const {
    return std::make_unique<UnionSet>(clone(), other.clone());
}

std::unique_ptr<Set> PredicateSet::intersect(const Set& other) const {
    return std::make_unique<IntersectionSet>(clone(), other.clone());
}

std::unique_ptr<Set> PredicateSet::complement() const {
    std::shared_ptr<const Set> self = clone();
    return std::make_unique<PredicateSet>(UniversalSet::instance().clone(), [self](double x) { return !self->contains(x); },
                                          "complement(" + text_ + ")");
}

std::unique_ptr<Set> PredicateSet::clone() const { return std::make_unique<PredicateSet>(*this); }

bool PredicateSet::equals(const Set& other) const {
    auto* o = dynamic_cast<const PredicateSet*>(&other);
    return o && o->predicate_ == predicate_;
}

} // namespace sets
} // namespace cppmath
