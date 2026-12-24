#include "cppmath/core/Bind.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Signature.hpp"
#include <functional>
#include <stdexcept>

namespace cppmath {
namespace core {

namespace {
// Whether e holds the atom called `name` (the constant i).
bool holds_atom(const Expression& e, const std::string& name) {
    if (auto* a = dynamic_cast<const Apply*>(&e)) {
        if (a->args().empty() && a->op().name() == name) return true;
        for (const auto& k : a->args())
            if (holds_atom(*k, name)) return true;
        return false;
    }
    if (auto* b = dynamic_cast<const Bind*>(&e)) {
        for (const auto& k : b->operands())
            if (holds_atom(*k, name)) return true;
    }
    return false;
}

// e with its free occurrences of the variable `from` renamed to `to` (inner binders of `from` shadow it).
ExprPtr renamed(const Expression& e, const std::string& from, const std::string& to) {
    if (auto* v = dynamic_cast<const Variable*>(&e)) return v->name() == from ? std::make_unique<Variable>(to, v->sort()) : e.clone();
    if (auto* a = dynamic_cast<const Apply*>(&e)) {
        std::vector<ExprPtr> args;
        for (const auto& k : a->args()) args.push_back(renamed(*k, from, to));
        return std::make_unique<Apply>(a->op(), std::move(args));
    }
    if (auto* b = dynamic_cast<const Bind*>(&e)) {
        std::vector<ExprPtr> operands;
        for (std::size_t i = 0; i < b->operands().size(); ++i) {
            const bool body = i + 1 == b->operands().size();
            operands.push_back(body && b->variable().name() == from ? b->operands()[i]->clone() : renamed(*b->operands()[i], from, to));
        }
        return std::make_unique<Bind>(b->op(), b->variable().name(), std::move(operands));
    }
    return e.clone();
}

// The name to bind: `variable`, unless it shadows a constant that the body also holds (i), so that printing it would
// make the constant read as the variable. Then a fresh name: i_1, i_2, ...
std::string unshadowed(const std::string& variable, const std::vector<ExprPtr>& operands) {
    const Signature& sig = Signature::standard();
    if (operands.empty() || !operands.back() || !sig.find_atom(variable) || !holds_atom(*operands.back(), variable)) return variable;
    const auto taken = free_variables(*operands.back());
    for (int n = 1;; ++n) {
        const std::string name = variable + "_" + std::to_string(n);
        if (!taken.count(name)) return name;
    }
}
} // namespace

Bind::Bind(const Operator& op, std::string variable, std::vector<ExprPtr> operands)
    : op_(&op), var_(unshadowed(variable, operands), op.bound_sort()), operands_(std::move(operands)) {
    if (var_.name() != variable && !operands_.empty() && operands_.back()) operands_.back() = renamed(*operands_.back(), variable, var_.name());
    // var_ is built first, so an invalid identifier already threw std::invalid_argument.
    if (op_->notation() != Notation::Binder && op_->notation() != Notation::SetBuilder)
        throw std::invalid_argument("Bind: operator '" + op_->name() + "' is not a binder");
    if (!op_->accepts_count(operands_.size()))
        throw std::invalid_argument("Bind: binder '" + op_->name() + "' cannot take " +
                                    std::to_string(operands_.size()) + " operand(s) after the variable");
    for (std::size_t i = 0; i < operands_.size(); ++i) {
        if (!operands_[i])
            throw std::invalid_argument("Bind: null operand " + std::to_string(i) + " to '" + op_->name() + "'");
        if (!op_->input_sort(i).accepts(operands_[i]->sort()))
            throw std::invalid_argument("Bind: operand " + std::to_string(i) + " of '" + op_->name() +
                                        "' must have sort " + op_->input_sort(i).name() + ", got " +
                                        operands_[i]->sort().name());
    }
}

ExprPtr Bind::clone() const {
    std::vector<ExprPtr> copies;
    copies.reserve(operands_.size());
    for (const auto& o : operands_) copies.push_back(o->clone());
    return std::make_unique<Bind>(*op_, var_.name(), std::move(copies));
}

bool Bind::equals(const Expression& other) const {
    return dynamic_cast<const Bind*>(&other) && alpha_equivalent(*this, other);
}

namespace {
// A hash that ignores the names of bound variables: an occurrence is hashed by how many binders
// up its own one is (its de Bruijn index), which renaming doesn't change.
std::size_t alpha_hash(const Expression& e, std::vector<std::string>& scope) {
    if (auto* x = dynamic_cast<const Variable*>(&e)) {
        for (std::size_t up = 0; up < scope.size(); ++up)
            if (scope[scope.size() - 1 - up] == x->name()) return detail::hash_combine(0x5, up);
        return x->hash();
    }
    if (auto* a = dynamic_cast<const Apply*>(&e)) {
        std::size_t h = detail::hash_combine(0x3, std::hash<std::string>()(a->op().name()));
        for (const auto& arg : a->args()) h = detail::hash_combine(h, alpha_hash(*arg, scope));
        return h;
    }
    if (auto* b = dynamic_cast<const Bind*>(&e)) {
        std::size_t h = detail::hash_combine(0x4, std::hash<std::string>()(b->op().name()));
        for (std::size_t i = 0; i + 1 < b->operands().size(); ++i) h = detail::hash_combine(h, alpha_hash(*b->operands()[i], scope));
        scope.push_back(b->variable().name());
        h = detail::hash_combine(h, alpha_hash(b->body(), scope));
        scope.pop_back();
        return h;
    }
    return e.hash();
}
} // namespace

std::size_t Bind::hash() const {
    std::vector<std::string> scope;
    return alpha_hash(*this, scope);
}

} // namespace core
} // namespace cppmath
