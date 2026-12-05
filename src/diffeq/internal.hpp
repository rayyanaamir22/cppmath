// Helpers shared by the ODE and PDE readers (not public API).
#pragma once
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Expression.hpp"
#include "cppmath/diffeq/pde_solve.hpp"
#include "cppmath/solve/problem.hpp"
#include <optional>
#include <string>
#include <vector>

namespace cppmath {
namespace diffeq {
namespace detail {

/// Statements separated by ;, new lines and (in LaTeX) \; $ signs, aligned environments and & are layout. Blank
/// statements are dropped.
std::vector<std::string> split_statements(const std::string& text);

/// One statement, read as LaTeX or plain text.
core::ExprPtr parse_text(const std::string& text, solve::Syntax syntax);

/// Rebuild e top-down; `rewrite` returns a replacement for a node, or nullptr to keep it and look inside.
template <class Rewrite>
core::ExprPtr rewrite_tree(const core::Expression& e, const Rewrite& rewrite) {
    if (core::ExprPtr r = rewrite(e)) return r;
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return e.clone();
    std::vector<core::ExprPtr> args;
    for (const auto& k : a->args()) args.push_back(rewrite_tree(*k, rewrite));
    return std::make_unique<core::Apply>(a->op(), std::move(args));
}

/// An evolution equation u_t = F (time order 1) or u_tt = F (time order 2), F in x, t, u, u_x, u_xx (and u_t for
/// order 2). For a linear F, also F = alpha u_xx + beta u_x + gamma u + delta u_t + source.
struct Evolution {
    std::string x, t;              ///< the space and time variables
    unsigned time_order = 1;       ///< 1 or 2
    std::string u, ux, uxx, ut;    ///< the names of u and its derivatives in F
    core::ExprPtr F;               ///< the right side
    bool linear = false;           ///< F is linear in u and its derivatives
    core::ExprPtr alpha, beta, gamma, delta, source;   ///< for a linear F
};

/// The evolution form of a PDE in x and t, or nothing if it doesn't have one.
std::optional<Evolution> as_evolution(const Pde& pde);

/// var from lhs = rhs by the equation solver; where the answer has cases, the generic one (true at sample values of
/// the other letters). Nothing if it can't be isolated exactly (solve.cpp).
std::optional<std::vector<core::ExprPtr>> isolate(const core::Expression& lhs, const core::Expression& rhs, const std::string& var);

/// The exact solvers (pde_exact.cpp): nothing if the method doesn't apply.
std::optional<PdeSolution> by_characteristics(const PdeProblem& problem, const PdeSolveOptions& options);
std::optional<PdeSolution> by_separation(const PdeProblem& problem, const PdeSolveOptions& options);

} // namespace detail
} // namespace diffeq
} // namespace cppmath
