// Definite integrals: exactly by an antiderivative and limits at the bounds, checked by quadrature, which is also the
// fallback. Kept apart from integrate.cpp so that code needing only antiderivative() doesn't link limits and quadrature.
#include "cppmath/calculus/integrate.hpp"
#include "cppmath/calculus/continuity.hpp"
#include "cppmath/calculus/limit.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/numerics/quadrature.hpp"
#include "cppmath/utils/format.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <set>
#include <stdexcept>

namespace cppmath {
namespace calculus {

namespace build = core::build;

namespace {
void require_variables(const core::Expression& f, const std::set<std::string>& allowed, const char* who) {
    for (const auto& v : core::free_variables(f))
        if (!allowed.count(v)) throw std::invalid_argument(std::string(who) + ": the integrand has another free variable, " + v);
}

double bound_value(const core::Expression& e, const char* who) {
    if (!core::free_variables(e).empty())
        throw std::invalid_argument(std::string(who) + ": a bound must be a closed expression, got " + e.toString());
    const double v = core::evaluate_real(e);
    if (std::isnan(v)) throw std::invalid_argument(std::string(who) + ": a bound is not a number");
    return v;
}

// The shorter of simplify's form and the one with like terms gathered.
core::ExprPtr tidy(const core::Expression& e) {
    core::ExprPtr plain = core::simplify(e);
    try {
        core::ExprPtr gathered = core::combine_like_terms(*plain);
        if (gathered->toString().size() < plain->toString().size()) return gathered;
    } catch (const std::exception&) {
    }
    return plain;
}

// A value subtracted reads plainly unless it is negative or compound: 1 - 0, but 1 - (-2), 1 - (a + b).
std::string bracketed(const std::string& latex) {
    const bool plain = latex.find_first_of("+- ") == std::string::npos;
    return plain ? latex : "\\left(" + latex + "\\right)";
}

struct Exact {
    core::ExprPtr value;
    double numeric;
};

// F(b⁻) − F(a⁺) for an antiderivative F of f, if there is one. Throws std::domain_error if a limit is infinite (the
// integral diverges at that end); returns nothing if no antiderivative or limit could be found.
std::optional<Exact> by_antiderivative(const core::Expression& f, const std::string& var, const core::Expression& a,
                                       const core::Expression& b, core::StepLog* log = nullptr) {
    core::ExprPtr F;
    const std::optional<core::StepLog::Checkpoint> mark = log ? std::optional<core::StepLog::Checkpoint>(log->checkpoint()) : std::nullopt;
    try {
        core::StepLog::Group group(log, "Find an antiderivative");
        F = antiderivative(f, var, log);
        group.result("F\\left(" + var + "\\right) = " + core::step_latex(*F));
    } catch (const std::exception&) {
        if (log) log->rollback(*mark);   // no antiderivative: its partial steps would only confuse
        return std::nullopt;
    }
    LimitResult upper, lower;
    try {
        upper = limit(*F, var, b, Side::Left);
        lower = limit(*F, var, a, Side::Right);
    } catch (const std::invalid_argument&) {
        return std::nullopt;
    } catch (const std::domain_error&) {
        return std::nullopt;   // F has no limit at an end (it oscillates): leave it to quadrature
    }
    if (std::isinf(upper.numeric) || std::isinf(lower.numeric))
        throw std::domain_error("definite_integral: the integral diverges (the antiderivative " + F->toString() +
                                " is infinite at an end)");
    if (!upper.exact || !lower.exact) return std::nullopt;
    if (log) {
        // F(b) − F(a), written with the bounds; at an infinite or singular bound these are limits.
        const bool improper = std::isinf(upper.numeric) || std::isinf(core::evaluate_real(a)) || std::isinf(core::evaluate_real(b));
        log->add("Evaluate at the bounds",
                 "F\\left(" + core::step_latex(b) + "\\right) - F\\left(" + core::step_latex(a) + "\\right) = " +
                     core::step_latex(*upper.value) + " - " + bracketed(core::step_latex(*lower.value)),
                 improper ? "an infinite bound means a limit of F there"
                          : "the evaluation theorem (fundamental theorem of calculus): $\\int_{a}^{b} f = F(b) - F(a)$ "
                            "when $f$ is continuous on $[a, b]$");
    }
    core::ExprPtr value = tidy(*build::sub(std::move(upper.value), std::move(lower.value)));
    return Exact{std::move(value), upper.numeric - lower.numeric};
}

IntegralResult combine(std::optional<Exact> exact, const std::optional<numerics::QuadratureResult>& numeric,
                       const char* who, core::StepLog* log = nullptr) {
    if (!numeric) {
        // Quadrature failed. An exact value can't be trusted then: a singularity inside the interval (where the
        // fundamental theorem doesn't apply) looks just like this.
        throw std::domain_error(std::string(who) + ": the integral diverges, or the integrand has a singularity in the "
                                                  "interval (quadrature did not converge)" +
                                (exact ? "; the antiderivative alone would give " + exact->value->toString() : ""));
    }
    if (exact) {
        const double scale = std::max(1.0, std::abs(exact->numeric));
        if (std::abs(exact->numeric - numeric->value) <= std::max(1e-7, 100 * numeric->error) * scale) {
            if (log) {
                log->add("Simplify", core::step_latex(*exact->value));
                log->add("Check numerically", "\\approx " + utils::format_number(numeric->value),
                         "adaptive Gauss-Kronrod quadrature agrees");
            }
            return {std::move(exact->value), exact->numeric, numeric->error, true, "antiderivative, checked by quadrature"};
        }
    }
    if (log)
        log->add("Integrate numerically", "\\approx " + utils::format_number(numeric->value),
                 exact ? "the antiderivative's value disagreed with quadrature, so the numerical value is given"
                       : "no elementary antiderivative was found; adaptive Gauss-Kronrod quadrature");
    return {build::num(numeric->value), numeric->value, numeric->error, false, "numerical (Gauss-Kronrod)"};
}
} // namespace

namespace {
// Bounds or an integrand with other symbols (∫₀ˣ sin t dt, ∫₀¹ a t dt): F(b) − F(a), substituted rather than taken as
// limits, since nothing can be checked numerically. This is the fundamental theorem of calculus: as a function of
// its upper bound x, ∫ₐˣ f is the antiderivative of f that is 0 at a.
IntegralResult symbolic_integral(const core::Expression& f, const std::string& var, const core::Expression& a,
                                 const core::Expression& b, core::StepLog* log) {
    for (const auto* bound : {&a, &b})
        if (core::free_variables(*bound).empty() && std::isinf(core::evaluate_real(*bound)))
            throw std::invalid_argument("definite_integral: an infinite bound with parameters in the integrand is not supported yet");
    core::ExprPtr F;
    {
        core::StepLog::Group group(log, "Find an antiderivative");
        try {
            F = antiderivative(f, var, log);
        } catch (const std::invalid_argument& e) {
            throw std::invalid_argument(std::string("definite_integral: with symbolic bounds or parameters an antiderivative is "
                                                    "needed, and none was found (") + e.what() + ")");
        }
        group.result("F\\left(" + var + "\\right) = " + core::step_latex(*F));
    }
    auto at = [&](const core::Expression& point) {
        core::Substitution s;
        s.bind(var, point);
        return tidy(*s.apply(*F));
    };
    core::ExprPtr upper = at(b), lower = at(a);
    if (log)
        log->add("Evaluate at the bounds",
                 "F\\left(" + core::step_latex(b) + "\\right) - F\\left(" + core::step_latex(a) + "\\right) = " +
                     core::step_latex(*upper) + " - " + bracketed(core::step_latex(*lower)),
                 "the fundamental theorem of calculus: $\\int_{a}^{b} f = F(b) - F(a)$ when $f$ is continuous between the bounds");
    core::ExprPtr value = tidy(*build::sub(std::move(upper), std::move(lower)));
    if (log) log->add("Simplify", core::step_latex(*value));
    double numeric = std::numeric_limits<double>::quiet_NaN();
    if (core::free_variables(*value).empty()) {
        try {
            numeric = core::evaluate_real(*value);
        } catch (const std::exception&) {
        }
    }
    return {std::move(value), numeric, 0, true,
            "antiderivative (fundamental theorem of calculus); valid where the integrand is continuous between the bounds"};
}
} // namespace

namespace {
// A point found numerically, written exactly when it is a simple rational or rational multiple of π (0, 1/2, π/2).
core::ExprPtr exact_point(double x) {
    const double pi = 3.14159265358979323846;
    for (int q = 1; q <= 12; ++q) {
        const double n = std::round(x * q);
        if (std::fabs(x * q - n) <= 1e-9 * std::max(1.0, std::fabs(x * q)))
            return tidy(*build::div(build::num(n), build::num(q)));
        const double m = std::round(x / pi * q);
        if (m != 0 && std::fabs(x / pi * q - m) <= 1e-9 * std::max(1.0, std::fabs(x / pi * q)))
            return tidy(*build::div(build::mul(build::num(m), build::pi()), build::num(q)));
    }
    return build::num(x);
}

// The points strictly inside (lo, hi) where f, or its antiderivative F, is not continuous: the fundamental theorem
// holds on each piece between them, not across. Throws std::domain_error where f is undefined on a whole interval.
std::vector<double> breaks(const core::Expression& f, const std::string& var, double lo, double hi) {
    std::vector<double> out;
    auto inside = [&](double x) {
        const double margin = 1e-9 * std::max(1.0, std::max(std::fabs(lo), std::fabs(hi)));
        return x > lo + margin && x < hi - margin;
    };
    for (const Discontinuity& d : discontinuities(f, var, lo, hi)) {
        if (!d.is_point())
            throw std::domain_error("definite_integral: the integrand is not defined on [" + utils::format_number(d.from) + ", " +
                                    utils::format_number(d.to) + "] (" + d.reason + ")");
        if (inside(d.from)) out.push_back(d.from);
    }
    // F can jump where f is continuous: an antiderivative built from tan(x/2) does at x = π. Each piece takes F's
    // limits at its ends, so splitting there gives the right value.
    try {
        const core::ExprPtr F = antiderivative(f, var);
        for (const Discontinuity& d : discontinuities(*F, var, lo, hi))
            if (d.is_point() && inside(d.from)) out.push_back(d.from);
    } catch (const std::exception&) {
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end(), [](double x, double y) { return std::fabs(x - y) <= 1e-9 * std::max(1.0, std::fabs(x)); }),
              out.end());
    return out;
}
} // namespace

IntegralResult definite_integral(const core::Expression& f, const std::string& var, const core::Expression& a,
                                 const core::Expression& b, core::StepLog* log) {
    bool symbolic = !core::free_variables(a).empty() || !core::free_variables(b).empty();
    for (const auto& v : core::free_variables(f)) symbolic = symbolic || v != var;
    if (symbolic) return symbolic_integral(f, var, a, b, log);
    const double lo = bound_value(a, "definite_integral"), hi = bound_value(b, "definite_integral");
    if (lo == hi) return {build::num(0), 0, 0, true, "empty interval"};
    if (lo > hi) {   // ∫ₐᵇ = −∫ᵇₐ
        if (log) log->add("Swap the bounds", "", "the integral from a to b is minus the integral from b to a");
        IntegralResult r = definite_integral(f, var, b, a, log);
        r.value = tidy(*build::neg(std::move(r.value)));
        r.numeric = -r.numeric;
        return r;
    }
    // The fundamental theorem needs f continuous on [a, b]: split at the points where it isn't, and add the pieces,
    // each with limits of F at its ends (so a piece that diverges is reported as such).
    if (std::isfinite(lo) && std::isfinite(hi)) {
        const std::vector<double> cuts = breaks(f, var, lo, hi);
        if (!cuts.empty()) {
            std::vector<core::ExprPtr> points;
            points.push_back(a.clone());
            for (double x : cuts) points.push_back(exact_point(x));
            points.push_back(b.clone());
            if (log) {
                std::string where;
                for (std::size_t i = 1; i + 1 < points.size(); ++i) where += (where.empty() ? "" : ", ") + core::step_latex(*points[i]);
                log->add("Split the interval", var + " = " + where,
                         "the integrand or its antiderivative is not continuous there, and the fundamental theorem of calculus "
                         "needs continuity: integrate each piece, with limits at its ends");
            }
            core::ExprPtr total;
            double numeric = 0, error = 0;
            bool exact = true;
            for (std::size_t i = 0; i + 1 < points.size(); ++i) {
                core::StepLog::Group group(log, "Integrate from $" + core::step_latex(*points[i]) + "$ to $" +
                                                    core::step_latex(*points[i + 1]) + "$");
                IntegralResult piece = definite_integral(f, var, *points[i], *points[i + 1], log);
                numeric += piece.numeric;
                error += piece.error;
                exact = exact && piece.exact;
                total = total ? build::add(std::move(total), std::move(piece.value)) : std::move(piece.value);
            }
            core::ExprPtr value = exact ? tidy(*total) : build::num(numeric);
            if (log) log->add("Add the pieces", core::step_latex(*value));
            return {std::move(value), numeric, error, exact,
                    std::string("split where the integrand is not continuous; ") + (exact ? "exact on each piece" : "numerical on some piece")};
        }
    }
    std::optional<Exact> exact = by_antiderivative(f, var, a, b, log);
    std::optional<numerics::QuadratureResult> numeric;
    try {
        numeric = numerics::integrate(
            [&](double x) {
                core::Environment<double> env;
                env.bind(var, x);
                return core::evaluate_real(f, env);
            },
            lo, hi);
    } catch (const std::exception&) {
    }
    return combine(std::move(exact), numeric, "definite_integral", log);
}

IntegralResult double_integral(const core::Expression& f, const std::string& x, const core::Expression& ax,
                               const core::Expression& bx, const std::string& y, const core::Expression& ay,
                               const core::Expression& by) {
    require_variables(f, {x, y}, "double_integral");
    const double x0 = bound_value(ax, "double_integral"), x1 = bound_value(bx, "double_integral");
    const double y0 = bound_value(ay, "double_integral"), y1 = bound_value(by, "double_integral");

    // Exactly, as iterated integrals: the inner one in y (x is a parameter, so the bounds are substituted rather than
    // taken as limits), then the outer one in x by definite_integral, which checks itself.
    std::optional<Exact> exact;
    if (std::isfinite(x0) && std::isfinite(x1) && std::isfinite(y0) && std::isfinite(y1)) {
        try {
            const core::ExprPtr G = antiderivative(f, y);
            core::Substitution top, bottom;
            top.bind(y, by);
            bottom.bind(y, ay);
            const core::ExprPtr inner = tidy(*build::sub(top.apply(*G), bottom.apply(*G)));
            IntegralResult outer = definite_integral(*inner, x, ax, bx);
            if (outer.exact) exact = Exact{std::move(outer.value), outer.numeric};
        } catch (const std::exception&) {
        }
    }
    std::optional<numerics::QuadratureResult> numeric;
    try {
        numeric = numerics::integrate2d(
            [&](double xv, double yv) {
                core::Environment<double> env;
                env.bind(x, xv);
                env.bind(y, yv);
                return core::evaluate_real(f, env);
            },
            x0, x1, y0, y1);
    } catch (const std::exception&) {
    }
    return combine(std::move(exact), numeric, "double_integral");
}

} // namespace calculus
} // namespace cppmath
