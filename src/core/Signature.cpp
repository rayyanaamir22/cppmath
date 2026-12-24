#include "cppmath/core/Signature.hpp"
#include "cppmath/core/Identifier.hpp"
#include <set>
#include <stdexcept>

namespace cppmath {
namespace core {

const Operator& Signature::add(Operator op) {
    if (by_name_.count(op.name()))
        throw std::invalid_argument("Signature: duplicate operator name '" + op.name() + "'");
    const auto key = std::make_pair(op.notation(), op.symbol());
    if (aliases_.count(key))
        throw std::invalid_argument("Signature: symbol '" + op.symbol() + "' is already an alias with this notation");
    const auto existing = by_symbol_.find(key);
    if (existing != by_symbol_.end()) {
        for (const Operator* other : existing->second)
            if (other->input_sorts() == op.input_sorts() && other->arity().variadic == op.arity().variadic)
                throw std::invalid_argument("Signature: symbol '" + op.symbol() + "' already has an overload with these argument sorts");
        const Operator& first = *existing->second.front();
        if (first.precedence() != op.precedence() || first.assoc() != op.assoc())
            throw std::invalid_argument("Signature: overloads of '" + op.symbol() + "' must share precedence and associativity");
        if (op.notation() == Notation::Binder &&
            (first.arity().count != op.arity().count || first.bound_sort() != op.bound_sort()))
            throw std::invalid_argument("Signature: overloads of binder '" + op.symbol() + "' must share operand count and bound sort");
    }
    ops_.push_back(std::make_unique<Operator>(std::move(op)));
    const Operator* stored = ops_.back().get();
    by_name_[stored->name()] = stored;
    by_symbol_[key].push_back(stored);
    return *stored;
}

namespace {
// Words (identifier-like symbols) are lexed as identifiers; everything else as operator tokens.
bool is_word_like(const std::string& s) { return identifier_char_length(s, 0, true) > 0; }
} // namespace

void Signature::add_alias(const std::string& alias, const std::string& op_name) {
    const Operator* op = find(op_name);
    if (!op) throw std::invalid_argument("Signature: cannot alias unknown operator '" + op_name + "'");
    if (alias.empty()) throw std::invalid_argument("Signature: an alias must be non-empty");
    if (op->notation() == Notation::Bracket || op->notation() == Notation::SetBuilder)
        throw std::invalid_argument("Signature: bracket operators cannot have aliases");
    const auto key = std::make_pair(op->notation(), alias);
    if (by_symbol_.count(key) || aliases_.count(key))
        throw std::invalid_argument("Signature: symbol '" + alias + "' already used with this notation");
    aliases_[key] = op->symbol();
}

void Signature::extend(const Signature& other) {
    for (const auto& op : other.ops_) add(*op);
    for (const auto& entry : other.aliases_)   // carry over the aliases too
        add_alias(entry.first.second, other.by_symbol_.at({entry.first.first, entry.second}).front()->name());
    bindable_atoms_.insert(other.bindable_atoms_.begin(), other.bindable_atoms_.end());   // and which atoms can be bound
}

bool Signature::is_reserved_word(const std::string& word) const {
    if (word.empty()) return false;
    if (find_atom(word) || find_function(word) || find_binder(word)) return true;
    return is_word_like(word) && (find_infix(word) || find_prefix(word) || find_postfix(word));
}

void Signature::allow_binding(const std::string& atom) {
    if (!find_atom(atom)) throw std::invalid_argument("allow_binding: no atom '" + atom + "'");
    bindable_atoms_.insert(atom);
}

bool Signature::is_bindable(const std::string& word) const {
    return !is_reserved_word(word) || bindable_atoms_.count(word) > 0;
}

std::vector<const Operator*> Signature::overloads(Notation notation, const std::string& symbol) const {
    auto it = by_symbol_.find({notation, symbol});
    if (it == by_symbol_.end()) {
        const auto alias = aliases_.find({notation, symbol});
        if (alias == aliases_.end()) return {};
        it = by_symbol_.find({notation, alias->second});
    }
    return it->second;
}

const Operator& Signature::resolve(Notation notation, const std::string& symbol, const std::vector<Sort>& sorts,
                                   const OverloadFilter& filter) const {
    std::vector<const Operator*> candidates;
    for (const Operator* op : overloads(notation, symbol))
        if (!filter || filter(*op)) candidates.push_back(op);
    if (candidates.empty()) throw std::invalid_argument("unknown operator '" + symbol + "'");
    if (candidates.size() == 1) return *candidates.front();

    auto describe = [&] {
        std::string out = "(";
        for (std::size_t i = 0; i < sorts.size(); ++i) out += (i ? ", " : "") + sorts[i].name();
        return out + ")";
    };
    // Fewest wildcard matches wins: with both f(Real) and f(Any), a Real argument means f(Real).
    const Operator* best = nullptr;
    std::size_t best_wildcards = 0;
    bool tied = false;
    for (const Operator* op : candidates) {
        if (!op->accepts_count(sorts.size())) continue;
        std::size_t wildcards = 0;
        bool fits = true;
        for (std::size_t i = 0; i < sorts.size() && fits; ++i) {
            fits = op->input_sort(i).accepts(sorts[i]);
            if (op->input_sort(i) != sorts[i]) ++wildcards;
        }
        if (!fits) continue;
        if (!best || wildcards < best_wildcards) {
            best = op;
            best_wildcards = wildcards;
            tied = false;
        } else if (wildcards == best_wildcards) {
            tied = true;
        }
    }
    if (!best) throw std::invalid_argument("no meaning of '" + symbol + "' accepts " + describe());
    if (tied) throw std::invalid_argument("'" + symbol + "' is ambiguous for " + describe());
    return *best;
}

const Operator* Signature::find(const std::string& name) const {
    auto it = by_name_.find(name);
    return it == by_name_.end() ? nullptr : it->second;
}

const Operator& Signature::get(const std::string& name) const {
    const Operator* op = find(name);
    if (!op) throw std::out_of_range("Signature: unknown operator '" + name + "'");
    return *op;
}

const Operator* Signature::find_symbol(Notation n, const std::string& symbol) const {
    const auto found = overloads(n, symbol);
    return found.empty() ? nullptr : found.front();
}

std::vector<std::string> Signature::operator_symbols() const {
    std::set<std::string> unique;   // "-" is both infix and prefix
    auto consider = [&](Notation n, const std::string& symbol) {
        if (n == Notation::FunctionCall || n == Notation::Bracket || n == Notation::SetBuilder) return;
        if (!is_word_like(symbol)) unique.insert(symbol);
    };
    for (const auto& entry : by_symbol_) consider(entry.first.first, entry.first.second);
    for (const auto& entry : aliases_) consider(entry.first.first, entry.first.second);
    return std::vector<std::string>(unique.begin(), unique.end());
}

const Signature& Signature::standard() {
    // Function-local static: built once, lives until program exit, so every
    // Expression that points into it is safe.
    static const Signature sig = [] {
        Signature s;
        const Sort R = Sort::Real();
        auto infix = [&](const char* name, const char* sym, int prec, Assoc assoc, Properties props) {
            s.add(Operator(name, sym, Arity::fixed(2), {R, R}, R, Notation::Infix, prec, assoc, props));
        };
        auto function = [&](const char* name) {
            s.add(Operator(name, name, Arity::fixed(1), {R}, R, Notation::FunctionCall));
        };
        auto atom = [&](const char* name) {
            s.add(Operator(name, name, Arity::fixed(0), {}, R, Notation::Atom));
        };

        infix("add", "+", 10, Assoc::Left, {true, true});
        infix("sub", "-", 10, Assoc::Left, {false, false});
        infix("mul", "*", 20, Assoc::Left, {true, true});
        infix("div", "/", 20, Assoc::Left, {false, false});
        infix("pow", "^", 40, Assoc::Right, {false, false});
        s.add(Operator("neg", "-", Arity::fixed(1), {R}, R, Notation::Prefix, 30));

        for (const char* f : {"sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh", "exp", "log", "sqrt", "abs"}) function(f);
        // diff(y, x, ...): the derivative of an unknown function y with respect to x, ... in turn (a multi-index, so
        // diff(u, x, t) is a mixed partial). It is notation for differential equations: it has no numerical value.
        s.add(Operator("diff", "diff", Arity::at_least(2), {R}, R, Notation::FunctionCall));
        atom("pi");
        atom("e");
        // The imaginary unit, i² = -1. It has no value over the reals (core::evaluate_complex gives it one). Sums are
        // so often indexed by i that a binder may still bind the name: inside sum(i, 1, n, i^2), i is the index.
        atom("i");
        s.allow_binding("i");

        atom("inf");   // +infinity, so that sets::IntervalSet's text "(-inf, 0]" parses

        // ---- relations, logic and sets (sorts: Real, Bool, Set) ---------------------------------
        // Unicode is written as escapes: \u2229 ∩, \u2205 ∅, \u211d ℝ (the same text that
        // sets::Set::toString prints), and the aliases \u2208 ∈, \u222a ∪, \u2264 ≤, \u2265 ≥,
        // \u2260 ≠, \u2227 ∧, \u2228 ∨, \u00ac ¬.
        const Sort B = Sort::Bool(), St = Sort::Set(), Fn = Sort::Function();
        // Precedence, loosest to tightest: or 2, and 3, not 4, relations and `in` 5, U 7, ∩ 8,
        // then the arithmetic ones above. So `x in A U B and y < 3` reads as
        // `(x in (A U B)) and (y < 3)`.
        auto relation = [&](const char* name, const char* sym) {
            s.add(Operator(name, sym, Arity::fixed(2), {R, R}, B, Notation::Infix, 5));
        };
        relation("lt", "<");
        relation("le", "<=");
        relation("gt", ">");
        relation("ge", ">=");
        // Equality is overloaded: both sides must have the same sort, checked when the tree is built.
        for (const auto& sort : {std::make_pair("", R), std::make_pair("_bool", B), std::make_pair("_set", St)}) {
            s.add(Operator(std::string("eq") + sort.first, "=", Arity::fixed(2), {sort.second, sort.second}, B, Notation::Infix, 5));
            s.add(Operator(std::string("ne") + sort.first, "!=", Arity::fixed(2), {sort.second, sort.second}, B, Notation::Infix, 5));
        }

        s.add(Operator("or", "or", Arity::fixed(2), {B, B}, B, Notation::Infix, 2, Assoc::Left, {true, true}));
        s.add(Operator("and", "and", Arity::fixed(2), {B, B}, B, Notation::Infix, 3, Assoc::Left, {true, true}));
        s.add(Operator("not", "not", Arity::fixed(1), {B}, B, Notation::Prefix, 4));

        s.add(Operator("in", "in", Arity::fixed(2), {R, St}, B, Notation::Infix, 5));
        s.add(Operator("union", "U", Arity::fixed(2), {St, St}, St, Notation::Infix, 7, Assoc::Left, {true, true}));
        s.add(Operator("intersection", "\u2229", Arity::fixed(2), {St, St}, St, Notation::Infix, 8, Assoc::Left, {true, true}));
        s.add(Operator("difference", "\\", Arity::fixed(2), {St, St}, St, Notation::Infix, 7));
        s.add(Operator("subset", "subset", Arity::fixed(2), {St, St}, B, Notation::Infix, 5));
        s.add(Operator("cardinality", "cardinality", Arity::fixed(1), {St}, R, Notation::FunctionCall));
        s.add(Operator("complement", "complement", Arity::fixed(1), {St}, St, Notation::FunctionCall));

        s.add(Operator("empty_set", "\u2205", Arity::fixed(0), {}, St, Notation::Atom));
        s.add(Operator("universe", "\u211d", Arity::fixed(0), {}, St, Notation::Atom));
        s.add(Operator("true", "true", Arity::fixed(0), {}, B, Notation::Atom));
        s.add(Operator("false", "false", Arity::fixed(0), {}, B, Notation::Atom));

        // Intervals [a, b), (a, b], ... with Real endpoints, and finite sets {a, b, c}.
        for (const char* d : {"[]", "[)", "(]", "()"}) {
            std::string name = std::string("interval_") + (d[0] == '[' ? "c" : "o") + (d[1] == ']' ? "c" : "o");
            s.add(Operator(name, d, Arity::fixed(2), {R, R}, St, Notation::Bracket));
        }
        s.add(Operator("finite_set", "{}", Arity::at_least(0), {R}, St, Notation::Bracket));

        // Alternative spellings that are read but never printed.
        for (auto a : {std::make_pair("\u2208", "in"), std::make_pair("\u222a", "union"), std::make_pair("\u2264", "le"),
                       std::make_pair("\u2265", "ge"), std::make_pair("\u2260", "ne"), std::make_pair("==", "eq"),
                       std::make_pair("\u2227", "and"), std::make_pair("\u2228", "or"), std::make_pair("\u00ac", "not"),
                       std::make_pair("emptyset", "empty_set"), std::make_pair("reals", "universe")})
            s.add_alias(a.first, a.second);

        // sum(i, lo, hi, body) = body(lo) + ... + body(hi); prod likewise with *.
        // Operands: lo, hi, body. The bound variable i is a Real.
        for (const char* b : {"sum", "prod"})
            s.add(Operator(b, b, Arity::fixed(3), {R, R, R}, R, Notation::Binder, 0, Assoc::Left, {}, R));
        // integral(x, a, b, f): the definite integral of f for x from a to b
        s.add(Operator("integral", "integral", Arity::fixed(3), {R, R, R}, R, Notation::Binder, 0, Assoc::Left, {}, R));
        // forall(x, A, P) and exists(x, A, P): P holds for every / some x in A
        for (const char* b : {"forall", "exists"})
            s.add(Operator(b, b, Arity::fixed(2), {St, B}, B, Notation::Binder, 0, Assoc::Left, {}, R));
        // {x in A | P}
        s.add(Operator("set_builder", "{|}", Arity::fixed(2), {St, B}, St, Notation::SetBuilder, 0, Assoc::Left, {}, R));
        // lambda(x, body) is a function value; apply(f, a) calls it
        s.add(Operator("lambda", "lambda", Arity::fixed(1), {R}, Fn, Notation::Binder, 0, Assoc::Left, {}, R));
        s.add(Operator("apply", "apply", Arity::fixed(2), {Fn, R}, R, Notation::FunctionCall));
        // if(condition, a, b): only the chosen branch is evaluated
        s.add(Operator("if", "if", Arity::fixed(3), {B, R, R}, R, Notation::FunctionCall));
        s.add(Operator("if_bool", "if", Arity::fixed(3), {B, B, B}, B, Notation::FunctionCall));
        s.add(Operator("if_set", "if", Arity::fixed(3), {B, St, St}, St, Notation::FunctionCall));
        s.add(Operator("factorial", "!", Arity::fixed(1), {R}, R, Notation::Postfix, 50));

        for (auto a : {std::make_pair("\u2211", "sum"), std::make_pair("\u220f", "prod"), std::make_pair("\u222b", "integral"),
                       std::make_pair("\u2200", "forall"), std::make_pair("\u2203", "exists"), std::make_pair("\u03bb", "lambda"),
                       std::make_pair("\u2216", "difference"), std::make_pair("\u2286", "subset"),
                       std::make_pair("\u03c0", "pi"), std::make_pair("\u221e", "inf")})   // ∑ ∏ ∫ ∀ ∃ λ ∖ ⊆ π ∞
            s.add_alias(a.first, a.second);
        return s;
    }();
    return sig;
}

} // namespace core
} // namespace cppmath
