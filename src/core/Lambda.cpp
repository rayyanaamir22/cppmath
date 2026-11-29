#include "cppmath/core/Lambda.hpp"
#include "cppmath/core/Fold.hpp"
#include "cppmath/core/Substitution.hpp"

namespace cppmath {
namespace core {

ExprPtr beta_reduce(const Expression& expr) {
    return transform(expr, [](ExprPtr node) -> ExprPtr {
        auto* call = dynamic_cast<const Apply*>(node.get());
        if (!call || call->op().name() != "apply") return node;
        auto* fn = dynamic_cast<const Bind*>(call->args()[0].get());
        if (!fn || fn->op().name() != "lambda") return node;
        // Body and argument are already reduced, and neither can be a function, so substituting
        // one into the other creates no new apply(lambda(...), ...).
        Substitution s;
        s.bind(fn->variable().name(), *call->args()[1]);
        return s.apply(fn->body());
    });
}

} // namespace core
} // namespace cppmath
