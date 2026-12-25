/**
 * @file line_integral.cpp
 * @brief Line integrals, potentials and the gradient theorem, and Green's theorem on rectangles.
 */
#include "cppmath/calculus/line_integral.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/numerics/quadrature.hpp"
#include "cppmath/utils/format.hpp"
#include <cmath>
#include <random>
#include <stdexcept>

namespace cppmath {
namespace calculus {

namespace b = core::build;
using core::ExprPtr;

namespace {
ExprPtr tidy(const core::Expression& e) {
    ExprPtr plain = core::simplify(e);
    try {
        ExprPtr gathered = core::combine_like_terms(*plain);
        if (gathered->toString().size() < plain->toString().size()) return gathered;
    } catch (const std::exception&) {
    }
    return plain;
}

// Sample points for numerical checks: a fixed pseudo-random set in [-2, 2]^n, skipping points where e is undefined.
std::vector<core::Environment<double>> samples(const std::vector<std::string>& vars) {
    std::mt19937 rng(29);
    std::uniform_real_distribution<double> u(-2, 2);
    std::vector<core::Environment<double>> out(12);
    for (auto& env : out)
        for (const auto& v : vars) env.bind(v, u(rng));
    return out;
}

// Whether e is 0: literally after simplifying, or at every sample point where it can be evaluated (and there are some).
bool vanishes(const core::Expression& e, const std::vector<std::string>& vars) {
    const ExprPtr s = tidy(e);
    if (auto* c = dynamic_cast<const core::Constant*>(s.get()); c && c->value() == 0) return true;
    int evaluated = 0;
    for (const auto& env : samples(vars)) {
        double v;
        try {
            v = core::evaluate_real(*s, env);
        } catch (const std::exception&) {
            continue;
        }
        if (!std::isfinite(v)) continue;
        if (std::fabs(v) > 1e-9) return false;
        ++evaluated;
    }
    return evaluated >= 6;
}

// e with each variable replaced by the curve's component: e(r(t)).
ExprPtr along(const core::Expression& e, const std::vector<std::string>& vars, const Curve& c) {
    core::Substitution s;
    for (std::size_t i = 0; i < vars.size(); ++i) s.bind(vars[i], *c.point[i]);
    return s.apply(e);
}

void check(const std::vector<std::string>& vars, const Curve& c, std::size_t field_size) {
    if (field_size != vars.size() || c.point.size() != vars.size())
        throw std::invalid_argument("line_integral: the field, the variables and the curve must have the same dimension");
    if (!c.from || !c.to || !core::free_variables(*c.from).empty() || !core::free_variables(*c.to).empty())
        throw std::invalid_argument("line_integral: the curve's bounds must be closed expressions");
    for (const auto& x : c.point)
        for (const auto& v : core::free_variables(*x))
            if (v != c.parameter) throw std::invalid_argument("line_integral: the curve's components may depend only on " + c.parameter);
}

// The parametrised integrand F(r(t)) · r'(t).
ExprPtr work_integrand(const ExpressionVector& field, const std::vector<std::string>& vars, const Curve& c) {
    ExprPtr sum;
    for (std::size_t i = 0; i < vars.size(); ++i) {
        ExprPtr term = b::mul(along(*field[i], vars, c), differentiate(*c.point[i], c.parameter));
        sum = sum ? b::add(std::move(sum), std::move(term)) : std::move(term);
    }
    return tidy(*sum);
}

// ∫ g(t) dt over [a, b] numerically, or nothing if quadrature fails.
std::optional<double> quadrature(const core::Expression& g, const std::string& t, double a, double b) {
    try {
        return numerics::integrate(
                   [&](double x) {
                       core::Environment<double> env;
                       env.bind(t, x);
                       return core::evaluate_real(g, env);
                   },
                   a, b)
            .value;
    } catch (const std::exception&) {
        return std::nullopt;
    }
}
} // namespace

std::optional<ExprPtr> potential(const ExpressionVector& field, const std::vector<std::string>& vars) {
    if (field.size() != vars.size()) throw std::invalid_argument("potential: the field and the variables differ in size");
    // Conservative only if the Jacobian is symmetric.
    for (std::size_t i = 0; i < vars.size(); ++i)
        for (std::size_t j = i + 1; j < vars.size(); ++j)
            if (!vanishes(*b::sub(differentiate(*field[i], vars[j]), differentiate(*field[j], vars[i])), vars)) return std::nullopt;
    ExprPtr f = b::num(0);
    try {
        for (std::size_t k = 0; k < vars.size(); ++k) {
            // What F_k still needs beyond ∂f/∂x_k; by the symmetry it doesn't depend on x_1 .. x_{k-1}.
            const ExprPtr rest = tidy(*b::sub(field[k]->clone(), differentiate(*f, vars[k])));
            if (vanishes(*rest, vars)) continue;
            f = tidy(*b::add(std::move(f), antiderivative(*rest, vars[k])));
        }
    } catch (const std::invalid_argument&) {   // no antiderivative found
        return std::nullopt;
    }
    for (std::size_t k = 0; k < vars.size(); ++k)   // the check: ∇f = F
        if (!vanishes(*b::sub(differentiate(*f, vars[k]), field[k]->clone()), vars)) return std::nullopt;
    return f;
}

IntegralResult line_integral(const ExpressionVector& field, const std::vector<std::string>& vars, const Curve& c,
                             core::StepLog* log) {
    check(vars, c, field.size());
    const ExprPtr integrand = work_integrand(field, vars, c);
    const double a = core::evaluate_real(*c.from), bb = core::evaluate_real(*c.to);
    if (auto f = potential(field, vars)) {
        // The gradient theorem: f at the end minus f at the start.
        core::Substitution at_end, at_start;
        at_end.bind(c.parameter, *c.to);
        at_start.bind(c.parameter, *c.from);
        Curve point_end{{}, c.parameter, c.to->clone(), c.to->clone()}, point_start{{}, c.parameter, c.from->clone(), c.from->clone()};
        for (const auto& x : c.point) {
            point_end.point.push_back(tidy(*at_end.apply(*x)));
            point_start.point.push_back(tidy(*at_start.apply(*x)));
        }
        const ExprPtr value = tidy(*b::sub(along(**f, vars, point_end), along(**f, vars, point_start)));
        double numeric = std::nan("");
        try {
            numeric = core::evaluate_real(*value);
        } catch (const std::exception&) {
        }
        const auto direct = quadrature(*integrand, c.parameter, a, bb);
        if (direct && std::isfinite(numeric) && std::fabs(*direct - numeric) <= 1e-7 * std::max(1.0, std::fabs(numeric))) {
            if (log) {
                std::string ends;
                for (std::size_t i = 0; i < vars.size(); ++i) ends += (i ? ", " : "") + core::step_latex(*point_end.point[i]);
                std::string starts;
                for (std::size_t i = 0; i < vars.size(); ++i) starts += (i ? ", " : "") + core::step_latex(*point_start.point[i]);
                log->add("Find a potential", "f = " + core::step_latex(**f),
                         "the field is conservative: its Jacobian is symmetric, and $\\nabla f = F$");
                log->add("Use the gradient theorem", "f\\left(" + ends + "\\right) - f\\left(" + starts + "\\right) = " + core::step_latex(*value),
                         "the fundamental theorem for line integrals: $\\int_C \\nabla f \\cdot d\\mathbf{r} = f(\\mathbf{r}(b)) - "
                         "f(\\mathbf{r}(a))$, whatever the path");
            }
            return {value->clone(), numeric, 0, true, "the gradient theorem: f(end) - f(start) for a potential f"};
        }
        // The potential isn't continuous along this curve (a field with a hole): fall back to the parametrisation.
    }
    if (log) log->add("Parametrise", "F(\\mathbf{r}(t)) \\cdot \\mathbf{r}'(t) = " + core::step_latex(*integrand),
                      "$\\int_C F \\cdot d\\mathbf{r} = \\int_a^b F(\\mathbf{r}(t)) \\cdot \\mathbf{r}'(t)\\,dt$");
    IntegralResult r = definite_integral(*integrand, c.parameter, *c.from, *c.to, log);
    r.method = "parametrised: " + r.method;
    return r;
}

IntegralResult scalar_line_integral(const core::Expression& f, const std::vector<std::string>& vars, const Curve& c,
                                    core::StepLog* log) {
    check(vars, c, vars.size());
    ExprPtr speed_squared;
    for (const auto& x : c.point) {
        ExprPtr d = differentiate(*x, c.parameter);
        ExprPtr sq = b::pow(std::move(d), b::num(2));
        speed_squared = speed_squared ? b::add(std::move(speed_squared), std::move(sq)) : std::move(sq);
    }
    const ExprPtr integrand = tidy(*b::mul(along(f, vars, c), b::sqrt(tidy(*speed_squared))));
    if (log) log->add("Parametrise", "f(\\mathbf{r}(t))\\,\\lvert \\mathbf{r}'(t) \\rvert = " + core::step_latex(*integrand),
                      "$ds = \\lvert \\mathbf{r}'(t) \\rvert\\,dt$");
    IntegralResult r = definite_integral(*integrand, c.parameter, *c.from, *c.to, log);
    r.method = "parametrised by arc length: " + r.method;
    return r;
}

IntegralResult green_rectangle(const core::Expression& p, const core::Expression& q, const std::string& x,
                               const core::Expression& x0, const core::Expression& x1, const std::string& y,
                               const core::Expression& y0, const core::Expression& y1) {
    const ExprPtr curl = tidy(*b::sub(differentiate(q, x), differentiate(p, y)));   // the scalar curl ∂Q/∂x − ∂P/∂y
    IntegralResult r = double_integral(*curl, x, x0, x1, y, y0, y1);
    r.method = "Green's theorem: the double integral of dQ/dx - dP/dy; " + r.method;
    return r;
}

} // namespace calculus
} // namespace cppmath
