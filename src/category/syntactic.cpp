#include "cppmath/category/syntactic.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/Variable.hpp"
#include <set>

namespace cppmath {
namespace category {

using core::ExprPtr;

namespace {
ExprPtr variable(const Context::Entry& e) { return std::make_unique<core::Variable>(e.first, e.second); }

std::vector<ExprPtr> copies(const std::vector<ExprPtr>& terms) {
    std::vector<ExprPtr> out;
    for (const auto& t : terms) out.push_back(t->clone());
    return out;
}

std::vector<ExprPtr> variables_of(const std::vector<Context::Entry>& entries) {
    std::vector<ExprPtr> out;
    for (const auto& e : entries) out.push_back(variable(e));
    return out;
}

// `terms`, written over `from`, rewritten with `replacements` for its variables (simultaneously).
std::vector<ExprPtr> substitute(const std::vector<ExprPtr>& terms, const Context& from, const std::vector<ExprPtr>& replacements) {
    core::Substitution s;
    for (std::size_t i = 0; i < from.size(); ++i) s.bind(from.variables()[i].first, *replacements[i]);
    std::vector<ExprPtr> out;
    for (const auto& t : terms) out.push_back(s.apply(*t));
    return out;
}
} // namespace

Context::Context(std::vector<Entry> variables) : variables_(std::move(variables)) {
    std::set<std::string> seen;
    for (const auto& v : variables_) {
        core::Variable check(v.first, v.second);   // throws if the name is not an identifier
        if (!seen.insert(v.first).second) throw std::invalid_argument("Context: variable '" + v.first + "' is repeated");
    }
}

bool Context::operator==(const Context& o) const {
    if (size() != o.size()) return false;
    for (std::size_t i = 0; i < size(); ++i)
        if (variables_[i].second != o.variables_[i].second) return false;
    return true;
}

Morphism::Morphism(Context source, Context target, std::vector<ExprPtr> terms)
    : source_(std::move(source)), target_(std::move(target)), terms_(std::move(terms)) {
    if (terms_.size() != target_.size()) throw std::invalid_argument("Morphism: needs one term per target variable");
    std::set<std::string> allowed;
    for (const auto& v : source_.variables()) allowed.insert(v.first);
    for (std::size_t i = 0; i < terms_.size(); ++i) {
        if (!terms_[i]) throw std::invalid_argument("Morphism: null term");
        if (terms_[i]->sort() != target_.variables()[i].second)
            throw std::invalid_argument("Morphism: term " + terms_[i]->toString() + " does not have sort " + target_.variables()[i].second.name());
        for (const auto& name : core::free_variables(*terms_[i]))
            if (!allowed.count(name)) throw std::invalid_argument("Morphism: '" + name + "' is not a variable of the source");
    }
    // A name used at another sort than its context gives it would make composition ill-sorted; find it now.
    substitute(terms_, source_, variables_of(source_.variables()));
}

Morphism::Morphism(const Morphism& o) : source_(o.source_), target_(o.target_), terms_(copies(o.terms_)) {}

Morphism& Morphism::operator=(const Morphism& o) {
    if (this != &o) *this = Morphism(o);
    return *this;
}

Morphism Morphism::identity(const Context& context) {
    return Morphism(context, context, variables_of(context.variables()));
}

bool Morphism::equals(const Morphism& o) const {
    if (source_ != o.source_ || target_ != o.target_) return false;
    const auto renamed = substitute(o.terms_, o.source_, variables_of(source_.variables()));
    for (std::size_t i = 0; i < terms_.size(); ++i)
        if (!terms_[i]->equals(*renamed[i])) return false;
    return true;
}

std::string Morphism::toString() const {
    std::string out = "(";
    for (std::size_t i = 0; i < source_.size(); ++i) out += (i ? ", " : "") + source_.variables()[i].first;
    out += ") -> (";
    for (std::size_t i = 0; i < terms_.size(); ++i) out += (i ? ", " : "") + terms_[i]->toString();
    return out + ")";
}

Morphism compose(const Morphism& g, const Morphism& f) {
    if (f.target() != g.source()) throw std::invalid_argument("compose: the target of the first is not the source of the second");
    return Morphism(f.source(), g.target(), substitute(g.terms(), g.source(), f.terms()));
}

Context product(const Context& a, const Context& b) {
    std::vector<Context::Entry> entries = a.variables();
    std::set<std::string> taken;
    for (const auto& v : a.variables()) taken.insert(v.first);
    for (const auto& v : b.variables()) taken.insert(v.first);
    std::set<std::string> in_a;
    for (const auto& v : a.variables()) in_a.insert(v.first);
    for (const auto& v : b.variables()) {
        std::string name = v.first;
        if (in_a.count(name)) {
            for (int k = 1; taken.count(name); ++k) name = v.first + "_" + std::to_string(k);
            taken.insert(name);
        }
        entries.emplace_back(name, v.second);
    }
    return Context(std::move(entries));
}

Morphism first(const Context& a, const Context& b) {
    const Context p = product(a, b);
    const auto split = p.variables().begin() + static_cast<std::ptrdiff_t>(a.size());
    return Morphism(p, a, variables_of({p.variables().begin(), split}));
}

Morphism second(const Context& a, const Context& b) {
    const Context p = product(a, b);
    const auto split = p.variables().begin() + static_cast<std::ptrdiff_t>(a.size());
    return Morphism(p, b, variables_of({split, p.variables().end()}));
}

Morphism pair(const Morphism& f, const Morphism& g) {
    if (f.source() != g.source()) throw std::invalid_argument("pair: the sources differ");
    std::vector<ExprPtr> terms = copies(f.terms());
    for (auto& t : substitute(g.terms(), g.source(), variables_of(f.source().variables()))) terms.push_back(std::move(t));
    return Morphism(f.source(), product(f.target(), g.target()), std::move(terms));
}

} // namespace category
} // namespace cppmath
