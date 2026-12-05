#include "cppmath/core/Match.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/Variable.hpp"

namespace cppmath {
namespace core {

namespace {

// Extend `b` so that pattern p matches subject s. On failure `b` may hold partial bindings, so callers that try
// alternatives work on copies.
bool match_into(const Expression& p, const Expression& s, Bindings& b, const SlotTest& test) {
    if (auto* v = dynamic_cast<const Variable*>(&p)) {
        if (v->sort() != s.sort()) return false;
        auto it = b.find(v->name());
        if (it != b.end()) return it->second->equals(s);   // a repeated variable: the same tree again
        if (test && !test(v->name(), s)) return false;
        b[v->name()] = &s;
        return true;
    }
    auto* pa = dynamic_cast<const Apply*>(&p);
    auto* sa = dynamic_cast<const Apply*>(&s);
    if (!pa) return p.equals(s);   // a number, or a binder: only an equal tree matches
    if (!sa || pa->op().name() != sa->op().name() || pa->args().size() != sa->args().size()) return false;

    const auto& pk = pa->args();
    const auto& sk = sa->args();
    Bindings attempt = b;
    bool ok = true;
    for (std::size_t i = 0; ok && i < pk.size(); ++i) ok = match_into(*pk[i], *sk[i], attempt, test);
    if (ok) {
        b = std::move(attempt);
        return true;
    }
    if (pa->op().properties().commutative && pk.size() == 2) {   // a + b = b + a: try the other order
        attempt = b;
        if (match_into(*pk[0], *sk[1], attempt, test) && match_into(*pk[1], *sk[0], attempt, test)) {
            b = std::move(attempt);
            return true;
        }
    }
    return false;
}

} // namespace

std::optional<Bindings> match(const Expression& pattern, const Expression& subject, const SlotTest& test) {
    Bindings b;
    if (!match_into(pattern, subject, b, test)) return std::nullopt;
    return b;
}

std::optional<Bindings> match(const Expression& pattern, const Expression& subject, Bindings given,
                              const SlotTest& test) {
    if (!match_into(pattern, subject, given, test)) return std::nullopt;
    return given;
}

ExprPtr instantiate(const Expression& replacement, const Bindings& bindings) {
    Substitution s;
    for (const auto& kv : bindings) s.bind(kv.first, *kv.second);
    return s.apply(replacement);
}

} // namespace core
} // namespace cppmath
