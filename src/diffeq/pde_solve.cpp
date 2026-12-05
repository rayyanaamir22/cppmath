/**
 * @file pde_solve.cpp
 * @brief Solving PDEs: the dispatch, and the numerical methods (method of lines, Crank–Nicolson, red–black SOR).
 */
#include "cppmath/diffeq/pde_solve.hpp"
#include "internal.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/linalg/banded.hpp"
#include "cppmath/numerics/stencil.hpp"
#include "cppmath/utils/format.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cppmath {
namespace diffeq {

namespace detail {

std::optional<Evolution> as_evolution(const Pde& pde) {
    if (pde.independents.size() != 2 || pde.independents[1] != "t") return std::nullopt;
    namespace b = core::build;
    Evolution ev;
    ev.x = pde.independents[0];
    ev.t = "t";
    ev.u = pde.dependent;
    ev.ux = subscripted(ev.u, {ev.x}, pde.independents);
    ev.uxx = subscripted(ev.u, {ev.x, ev.x}, pde.independents);
    ev.ut = subscripted(ev.u, {ev.t}, pde.independents);
    const std::string utt = subscripted(ev.u, {ev.t, ev.t}, pde.independents);
    const core::ExprPtr f = pde.residual();
    if (core::contains_variable(*f, subscripted(ev.u, {ev.x, ev.t}, pde.independents))) return std::nullopt;
    const bool second = core::contains_variable(*f, utt);
    if (!second && !core::contains_variable(*f, ev.ut)) return std::nullopt;
    ev.time_order = second ? 2 : 1;
    const std::string top = second ? utt : ev.ut;
    const core::ExprPtr c = calculus::differentiate(*f, top);
    if (core::contains_variable(*c, top)) return std::nullopt;
    core::Substitution zero;
    zero.bind(top, core::Constant(0));
    ev.F = core::simplify(*b::neg(b::div(zero.apply(*f), c->clone())));
    // F may use only u, u_x, u_xx (and u_t for a second-order equation).
    std::vector<std::string> allowed = {ev.u, ev.ux, ev.uxx};
    if (second) allowed.push_back(ev.ut);
    for (const auto& v : core::free_variables(*ev.F)) {
        if (v == ev.x || v == ev.t || std::find(allowed.begin(), allowed.end(), v) != allowed.end()) continue;
        if (v.compare(0, ev.u.size() + 1, ev.u + "_") == 0) return std::nullopt;   // a higher derivative
    }
    // Linear: the coefficients of u, u_x, u_xx (u_t) are free of them.
    auto coefficient = [&](const std::string& name) { return calculus::differentiate(*ev.F, name); };
    ev.alpha = coefficient(ev.uxx);
    ev.beta = coefficient(ev.ux);
    ev.gamma = coefficient(ev.u);
    ev.delta = second ? coefficient(ev.ut) : b::num(0);
    ev.linear = true;
    for (const auto* e : {&ev.alpha, &ev.beta, &ev.gamma, &ev.delta})
        for (const auto& name : allowed) ev.linear = ev.linear && !core::contains_variable(**e, name);
    core::Substitution none;
    for (const auto& name : allowed) none.bind(name, core::Constant(0));
    ev.source = core::simplify(*none.apply(*ev.F));
    return ev;
}

} // namespace detail

namespace {
using core::Expression;
using core::ExprPtr;
using detail::Evolution;
namespace b = core::build;

double eval(const Expression& e, const core::Environment<double>& env) { return core::evaluate_real(e, env); }

double eval_at(const Expression& e, const std::string& var, double v) {
    core::Environment<double> env;
    env.bind(var, v);
    return core::evaluate_real(e, env);
}

// A boundary of the space interval: u = g(t) (Dirichlet) or u_x = g(t) (Neumann).
struct Edge {
    bool neumann = false;
    ExprPtr g, dg, ddg;   // g and its first two time derivatives (Dirichlet nodes move with them)
};

Edge edge(const PdeProblem& p, const Evolution& ev, double at) {
    Edge e;
    const PdeCondition* c = p.find(ev.x, at, {});
    if (!c) {
        c = p.find(ev.x, at, {ev.x});
        e.neumann = true;
    }
    if (!c)
        throw std::invalid_argument("no boundary condition at " + ev.x + " = " + utils::format_number(at) +
                                    " (give u(" + utils::format_number(at) + ", t) or u_" + ev.x + "(" + utils::format_number(at) + ", t))");
    e.g = c->value->clone();
    e.dg = calculus::differentiate(*e.g, ev.t);
    e.ddg = calculus::differentiate(*e.dg, ev.t);
    return e;
}

struct Setup {
    Evolution ev;
    double a = 0, bend = 0, h = 0, t0 = 0, T = 0;
    std::size_t n = 0;
    bool periodic = false;
    std::vector<double> x;
    Edge left, right;
    ExprPtr initial, initial_rate;   // u(x, t0) and (order 2) u_t(x, t0)
};

Setup set_up(const PdeProblem& p, const Evolution& ev, const PdeSolveOptions& o, std::vector<std::string>& notes) {
    Setup s;
    s.ev.x = ev.x;
    auto dom = p.domain.find(ev.x);
    if (dom == p.domain.end() || !std::isfinite(dom->second.lo) || !std::isfinite(dom->second.hi))
        throw std::invalid_argument("a numerical solution needs a bounded interval of " + ev.x + " (say " + ev.x + " in [0, 1])");
    s.a = dom->second.lo;
    s.bend = dom->second.hi;
    s.periodic = std::find(p.periodic.begin(), p.periodic.end(), ev.x) != p.periodic.end();
    s.n = std::max<std::size_t>(o.points, 5);
    s.h = s.periodic ? (s.bend - s.a) / s.n : (s.bend - s.a) / (s.n - 1);
    for (std::size_t i = 0; i < s.n; ++i) s.x.push_back(s.a + i * s.h);
    // Time: from the initial condition to end_time, the domain's end, or one unit.
    const PdeCondition* init = nullptr;
    for (const auto& c : p.conditions)
        if (c.variable == ev.t && c.derivative.empty()) init = &c;
    if (!init) throw std::invalid_argument("no initial condition " + ev.u + "(" + ev.x + ", t0) = ...");
    s.t0 = init->at;
    s.initial = init->value->clone();
    auto tdom = p.domain.find(ev.t);
    s.T = !std::isnan(o.end_time) ? o.end_time
          : (tdom != p.domain.end() && std::isfinite(tdom->second.hi)) ? tdom->second.hi : s.t0 + 1;
    if (ev.time_order == 2) {
        const PdeCondition* rate = p.find(ev.t, s.t0, {ev.t});
        if (rate) s.initial_rate = rate->value->clone();
        else {
            s.initial_rate = b::num(0);
            notes.push_back("no condition on " + ev.ut + " at t = " + utils::format_number(s.t0) + ": taken to be 0");
        }
    }
    if (!s.periodic) {
        s.left = edge(p, ev, s.a);
        s.right = edge(p, ev, s.bend);
    }
    return s;
}

std::vector<double> linspace(double a, double c, std::size_t n) {
    std::vector<double> out(n);
    for (std::size_t i = 0; i < n; ++i) out[i] = n == 1 ? a : a + (c - a) * static_cast<double>(i) / static_cast<double>(n - 1);
    return out;
}

// Values of a coefficient at the nodes, once if it doesn't depend on t (nullptr result: it does).
std::vector<double> at_nodes(const Expression& e, const Setup& s, double t) {
    std::vector<double> out(s.n);
    core::Environment<double> env;
    env.bind(s.ev.t, t);
    for (std::size_t i = 0; i < s.n; ++i) {
        env.bind(s.ev.x, s.x[i]);
        out[i] = eval(e, env);
    }
    return out;
}

// ---- the method of lines -------------------------------------------------------------------------------------------

PdeSolution method_of_lines(const PdeProblem& p, const Evolution& ev, const PdeSolveOptions& o) {
    PdeSolution out;
    out.form = PdeForm::Grid;
    out.dependent = p.pde.dependent;
    out.independents = p.pde.independents;
    Setup s = set_up(p, ev, o, out.notes);
    s.ev.t = ev.t;
    const std::size_t n = s.n;
    const double h = s.h;

    // Coefficients that don't depend on t are evaluated once.
    struct Coefficient {
        const Expression* e;
        bool steady;
        std::vector<double> values;
    };
    auto make = [&](const ExprPtr& e) {
        Coefficient c{e.get(), !core::contains_variable(*e, ev.t), {}};
        if (c.steady) c.values = at_nodes(*e, s, s.t0);
        return c;
    };
    std::vector<Coefficient> coeffs;
    if (ev.linear) coeffs = {make(ev.alpha), make(ev.beta), make(ev.gamma), make(ev.delta), make(ev.source)};

    const numerics::OdeFunction F = [&, n, h](double t, const linalg::Vector& Y) {
        std::vector<double> U(n), Ux(n, 0.0), Uxx(n, 0.0), V(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) U[i] = Y[i];
        if (ev.time_order == 2)
            for (std::size_t i = 0; i < n; ++i) V[i] = Y[n + i];
        numerics::second_difference(U, Uxx, h);   // interior points (SIMD where available)
        numerics::first_difference(U, Ux, h);
        core::Environment<double> env;
        env.bind(ev.t, t);
        double qa = 0, qb = 0;
        if (s.periodic) {
            Uxx[0] = (U[n - 1] - 2 * U[0] + U[1]) / (h * h);
            Uxx[n - 1] = (U[n - 2] - 2 * U[n - 1] + U[0]) / (h * h);
            Ux[0] = (U[1] - U[n - 1]) / (2 * h);
            Ux[n - 1] = (U[0] - U[n - 2]) / (2 * h);
        } else {
            // A Neumann end: a ghost point outside, u_{-1} = u_1 - 2h q, gives the second difference at the end.
            if (s.left.neumann) {
                qa = eval(*s.left.g, env);
                Uxx[0] = (2 * U[1] - 2 * U[0] - 2 * h * qa) / (h * h);
                Ux[0] = qa;
            }
            if (s.right.neumann) {
                qb = eval(*s.right.g, env);
                Uxx[n - 1] = (2 * U[n - 2] - 2 * U[n - 1] + 2 * h * qb) / (h * h);
                Ux[n - 1] = qb;
            }
        }
        std::vector<double> rate(n);
        for (std::size_t i = 0; i < n; ++i) {
            if (ev.linear) {
                auto value = [&](Coefficient& c) {
                    if (c.steady) return c.values[i];
                    env.bind(ev.x, s.x[i]);
                    return eval(*c.e, env);
                };
                const double alpha = value(coeffs[0]), beta = value(coeffs[1]);
                double ux = Ux[i];
                // Upwinding where there is no diffusion: u_t = beta u_x moves left if beta > 0.
                if (alpha == 0 && i > 0 && i + 1 < n) ux = beta > 0 ? (U[i + 1] - U[i]) / h : (U[i] - U[i - 1]) / h;
                rate[i] = alpha * Uxx[i] + beta * ux + value(coeffs[2]) * U[i] + value(coeffs[3]) * V[i] + value(coeffs[4]);
            } else {
                env.bind(ev.x, s.x[i]);
                env.bind(ev.u, U[i]);
                env.bind(ev.ux, Ux[i]);
                env.bind(ev.uxx, Uxx[i]);
                if (ev.time_order == 2) env.bind(ev.ut, V[i]);
                rate[i] = eval(*ev.F, env);
            }
        }
        linalg::Vector dY(Y.size());
        for (std::size_t i = 0; i < n; ++i) {
            if (ev.time_order == 1) dY[i] = rate[i];
            else {
                dY[i] = V[i];
                dY[n + i] = rate[i];
            }
        }
        // A Dirichlet end moves with its boundary value.
        if (!s.periodic) {
            const std::size_t ends[2] = {0, n - 1};
            const Edge* edges[2] = {&s.left, &s.right};
            for (int k = 0; k < 2; ++k) {
                if (edges[k]->neumann) continue;
                if (ev.time_order == 1) dY[ends[k]] = eval(*edges[k]->dg, env);
                else {
                    dY[ends[k]] = eval(*edges[k]->dg, env);
                    dY[n + ends[k]] = eval(*edges[k]->ddg, env);
                }
            }
        }
        return dY;
    };

    linalg::Vector Y0(ev.time_order * n);
    for (std::size_t i = 0; i < n; ++i) {
        Y0[i] = eval_at(*s.initial, ev.x, s.x[i]);
        if (ev.time_order == 2) Y0[n + i] = eval_at(*s.initial_rate, ev.x, s.x[i]);
    }
    if (!s.periodic) {   // the ends start on their boundary values
        if (!s.left.neumann) Y0[0] = eval_at(*s.left.g, ev.t, s.t0);
        if (!s.right.neumann) Y0[n - 1] = eval_at(*s.right.g, ev.t, s.t0);
    }
    const numerics::Trajectory traj = numerics::dormand_prince(F, s.t0, Y0, s.T, o.tolerances);

    GridSolution g;
    g.x = s.x;
    if (s.periodic) g.x.push_back(s.bend);   // the end, equal to the start
    g.y = linspace(s.t0, s.T, std::max<std::size_t>(o.snapshots, 2));
    for (double t : g.y) {
        const linalg::Vector Y = traj.at(t);
        std::vector<double> row(n);
        for (std::size_t i = 0; i < n; ++i) row[i] = Y[i];
        if (s.periodic) row.push_back(row[0]);
        g.values.push_back(std::move(row));
    }
    out.grid = std::move(g);
    out.method = "numerical: method of lines (" + std::to_string(n) + " points, central differences), Dormand-Prince in time";
    out.notes.push_back(std::to_string(traj.times.size() - 1) + " time steps, " + std::to_string(traj.evaluations) +
                        " evaluations of the semi-discrete system");
    if (ev.time_order == 1 && ev.linear && !core::free_variables(*ev.alpha).size() && core::evaluate_real(*ev.alpha) > 0)
        out.notes.push_back("diffusion makes this stiff for an explicit method (steps of about h^2); Crank-Nicolson is faster");
    if (!ev.linear)
        out.notes.push_back("the nonlinear right side is evaluated through the expression interpreter at every node and stage: "
                            "fine grids are slow (fewer points, or a shorter time, help)");
    return out;
}

// ---- Crank–Nicolson ------------------------------------------------------------------------------------------------

PdeSolution crank_nicolson(const PdeProblem& p, const Evolution& ev, const PdeSolveOptions& o) {
    if (ev.time_order != 1 || !ev.linear)
        throw std::invalid_argument("Crank-Nicolson needs a linear equation first order in time");
    for (const auto* c : {&ev.alpha, &ev.beta, &ev.gamma})
        if (core::contains_variable(**c, ev.t)) throw std::invalid_argument("Crank-Nicolson here needs coefficients that don't depend on t");
    PdeSolution out;
    out.form = PdeForm::Grid;
    out.dependent = p.pde.dependent;
    out.independents = p.pde.independents;
    Setup s = set_up(p, ev, o, out.notes);
    s.ev.t = ev.t;
    if (s.periodic) throw std::invalid_argument("Crank-Nicolson here needs Dirichlet or Neumann ends (periodic: use the method of lines)");
    const std::size_t n = s.n;
    const double h = s.h;
    const auto alpha = at_nodes(*ev.alpha, s, s.t0), beta = at_nodes(*ev.beta, s, s.t0), gamma = at_nodes(*ev.gamma, s, s.t0);
    const bool steady_source = !core::contains_variable(*ev.source, ev.t);
    const auto steady = at_nodes(*ev.source, s, s.t0);

    // L u at node i = lo[i] u[i-1] + di[i] u[i] + up[i] u[i+1] + extra[i](t), with the ghost points of Neumann ends.
    std::vector<double> lo(n, 0.0), di(n, 0.0), up(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        lo[i] = alpha[i] / (h * h) - beta[i] / (2 * h);
        di[i] = -2 * alpha[i] / (h * h) + gamma[i];
        up[i] = alpha[i] / (h * h) + beta[i] / (2 * h);
    }
    if (s.left.neumann) {
        up[0] = 2 * alpha[0] / (h * h);
        lo[0] = 0;
    }
    if (s.right.neumann) {
        lo[n - 1] = 2 * alpha[n - 1] / (h * h);
        up[n - 1] = 0;
    }
    auto forcing = [&](double t) {   // the source, plus the Neumann ends' known terms
        std::vector<double> f = steady_source ? steady : at_nodes(*ev.source, s, t);
        if (s.left.neumann) {
            const double q = eval_at(*s.left.g, ev.t, t);
            f[0] += -2 * alpha[0] * q / h + beta[0] * q;
        }
        if (s.right.neumann) {
            const double q = eval_at(*s.right.g, ev.t, t);
            f[n - 1] += 2 * alpha[n - 1] * q / h + beta[n - 1] * q;
        }
        return f;
    };

    double dt = o.time_step > 0 ? o.time_step : h;
    const std::size_t steps = std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil((s.T - s.t0) / dt - 1e-9)));
    dt = (s.T - s.t0) / steps;

    std::vector<double> U(n);
    for (std::size_t i = 0; i < n; ++i) U[i] = eval_at(*s.initial, ev.x, s.x[i]);
    if (!s.left.neumann) U[0] = eval_at(*s.left.g, ev.t, s.t0);
    if (!s.right.neumann) U[n - 1] = eval_at(*s.right.g, ev.t, s.t0);

    // (I - dt/2 L) U^{k+1} = (I + dt/2 L) U^k + dt/2 (f^k + f^{k+1})
    std::vector<double> A_lo(n), A_di(n), A_up(n);
    for (std::size_t i = 0; i < n; ++i) {
        A_lo[i] = -dt / 2 * lo[i];
        A_di[i] = 1 - dt / 2 * di[i];
        A_up[i] = -dt / 2 * up[i];
    }
    if (!s.left.neumann) { A_di[0] = 1; A_up[0] = 0; A_lo[0] = 0; }
    if (!s.right.neumann) { A_di[n - 1] = 1; A_lo[n - 1] = 0; A_up[n - 1] = 0; }

    GridSolution g;
    g.x = s.x;
    const std::size_t every = std::max<std::size_t>(1, steps / std::max<std::size_t>(o.snapshots - 1, 1));
    g.y.push_back(s.t0);
    g.values.push_back(U);
    std::vector<double> f_now = forcing(s.t0);
    for (std::size_t k = 0; k < steps; ++k) {
        const double t = s.t0 + k * dt, t1 = (k + 1 == steps) ? s.T : t + dt;
        const std::vector<double> f_next = forcing(t1);
        std::vector<double> rhs(n);
        for (std::size_t i = 0; i < n; ++i) {
            double Lu = di[i] * U[i];
            if (i > 0) Lu += lo[i] * U[i - 1];
            if (i + 1 < n) Lu += up[i] * U[i + 1];
            rhs[i] = U[i] + dt / 2 * Lu + dt / 2 * (f_now[i] + f_next[i]);
        }
        if (!s.left.neumann) rhs[0] = eval_at(*s.left.g, ev.t, t1);
        if (!s.right.neumann) rhs[n - 1] = eval_at(*s.right.g, ev.t, t1);
        U = linalg::solve_tridiagonal(A_lo, A_di, A_up, rhs);
        f_now = f_next;
        if ((k + 1) % every == 0 || k + 1 == steps) {
            g.y.push_back(t1);
            g.values.push_back(U);
        }
    }
    out.grid = std::move(g);
    out.method = "numerical: Crank-Nicolson (" + std::to_string(n) + " points, " + std::to_string(steps) + " steps of " +
                 utils::format_number(dt) + ")";
    out.notes.push_back("implicit and unconditionally stable: one tridiagonal solve per step");
    return out;
}

// ---- Poisson's equation: red-black SOR -----------------------------------------------------------------------------

PdeSolution poisson(const PdeProblem& p, const PdeSolveOptions& o) {
    const Pde& pde = p.pde;
    if (pde.independents.size() != 2) throw std::invalid_argument("Poisson's equation here is in two variables");
    const std::string& X = pde.independents[0];
    const std::string& Y = pde.independents[1];
    const ExprPtr f = pde.residual();
    const std::string uxx = subscripted(pde.dependent, {X, X}, pde.independents), uyy = subscripted(pde.dependent, {Y, Y}, pde.independents);
    const ExprPtr A = calculus::differentiate(*f, uxx), C = calculus::differentiate(*f, uyy);
    core::Substitution none;
    std::vector<std::string> symbols;
    for (const auto& v : core::free_variables(*f))
        if (v == pde.dependent || v.compare(0, pde.dependent.size() + 1, pde.dependent + "_") == 0) symbols.push_back(v);
    for (const auto& v : symbols)
        if (v != uxx && v != uyy) throw std::invalid_argument("the numerical elliptic solver handles A u_xx + C u_yy = f(x, y) only");
    if (!core::free_variables(*A).empty() || !core::free_variables(*C).empty())
        throw std::invalid_argument("the numerical elliptic solver needs constant coefficients");
    const double a = core::evaluate_real(*A), c = core::evaluate_real(*C);
    if (!(a > 0 && c > 0) && !(a < 0 && c < 0)) throw std::invalid_argument("not elliptic: A and C must have the same sign");
    for (const auto& v : symbols) none.bind(v, core::Constant(0));
    const ExprPtr source = core::simplify(*b::neg(none.apply(*f)));   // A u_xx + C u_yy = source

    auto bounds = [&](const std::string& v) {
        auto d = p.domain.find(v);
        if (d == p.domain.end() || !std::isfinite(d->second.lo) || !std::isfinite(d->second.hi))
            throw std::invalid_argument("Poisson's equation needs a bounded interval of " + v);
        return d->second;
    };
    const Interval ix = bounds(X), iy = bounds(Y);
    const std::size_t n = std::min<std::size_t>(std::max<std::size_t>(o.points, 5), 401);
    const double hx = (ix.hi - ix.lo) / (n - 1), hy = (iy.hi - iy.lo) / (n - 1);
    const auto xs = linspace(ix.lo, ix.hi, n), ys = linspace(iy.lo, iy.hi, n);
    std::vector<std::vector<double>> u(n, std::vector<double>(n, 0.0)), s(n, std::vector<double>(n, 0.0));

    auto side = [&](const std::string& v, double at) {
        const PdeCondition* cond = p.find(v, at, {});
        if (!cond) throw std::invalid_argument("Poisson's equation here needs u on every side; missing " + v + " = " + utils::format_number(at));
        return cond;
    };
    const PdeCondition* left = side(X, ix.lo);
    const PdeCondition* right = side(X, ix.hi);
    const PdeCondition* bottom = side(Y, iy.lo);
    const PdeCondition* top = side(Y, iy.hi);
    for (std::size_t j = 0; j < n; ++j) {
        u[j][0] = eval_at(*left->value, Y, ys[j]);
        u[j][n - 1] = eval_at(*right->value, Y, ys[j]);
    }
    for (std::size_t i = 0; i < n; ++i) {
        u[0][i] = eval_at(*bottom->value, X, xs[i]);
        u[n - 1][i] = eval_at(*top->value, X, xs[i]);
    }
    double smax = 0;
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < n; ++i) {
            core::Environment<double> env;
            env.bind(X, xs[i]);
            env.bind(Y, ys[j]);
            s[j][i] = eval(*source, env);
            smax = std::max(smax, std::fabs(s[j][i]));
        }

    // The optimal over-relaxation for the model problem on an n x n grid: 2 / (1 + sin(pi / (n - 1))).
    const double omega = 2 / (1 + std::sin(M_PI / (n - 1)));
    const double wx = a / (hx * hx), wy = c / (hy * hy), centre = 2 * wx + 2 * wy;
    std::size_t sweeps = 0;
    double residual = 0;
    for (; sweeps < o.max_iterations; ++sweeps) {
        for (int colour = 0; colour < 2; ++colour)   // red points (i + j even), then black: each colour only reads the other
            for (std::size_t j = 1; j + 1 < n; ++j)
                for (std::size_t i = 1 + (j + colour) % 2; i + 1 < n; i += 2) {
                    const double gs = (wx * (u[j][i - 1] + u[j][i + 1]) + wy * (u[j - 1][i] + u[j + 1][i]) - s[j][i]) / centre;
                    u[j][i] += omega * (gs - u[j][i]);
                }
        if (sweeps % 10 == 9) {
            residual = 0;
            for (std::size_t j = 1; j + 1 < n; ++j)
                for (std::size_t i = 1; i + 1 < n; ++i)
                    residual = std::max(residual, std::fabs(wx * (u[j][i - 1] - 2 * u[j][i] + u[j][i + 1]) +
                                                            wy * (u[j - 1][i] - 2 * u[j][i] + u[j + 1][i]) - s[j][i]));
            if (residual <= o.tolerance * std::max(1.0, smax)) break;
        }
    }
    if (sweeps == o.max_iterations) throw std::runtime_error("SOR did not converge in " + std::to_string(o.max_iterations) + " sweeps");
    PdeSolution out;
    out.form = PdeForm::Grid;
    out.dependent = pde.dependent;
    out.independents = pde.independents;
    out.grid = GridSolution{xs, ys, u};
    out.method = "numerical: 5-point stencil, red-black SOR (" + std::to_string(n) + " x " + std::to_string(n) + " grid)";
    out.notes.push_back(std::to_string(sweeps + 1) + " sweeps with omega = " + utils::format_number(omega) +
                        "; residual " + utils::format_number(residual));
    return out;
}

} // namespace

PdeSolution solve_pde(const PdeProblem& problem, const PdeSolveOptions& options) {
    using M = PdeSolveOptions::Method;
    const Classification kind = problem.pde.classify();
    const auto ev = detail::as_evolution(problem.pde);
    if (options.method == M::Auto || options.method == M::Exact) {
        if (auto s = detail::by_characteristics(problem, options)) return *s;
        if (auto s = detail::by_separation(problem, options)) return *s;
        if (options.method == M::Exact)
            throw std::invalid_argument("no exact method applies to " + problem.pde.toString() + " (" + kind.description + ")");
    }
    if (options.method == M::CrankNicolson) {
        if (!ev) throw std::invalid_argument("Crank-Nicolson needs an evolution equation u_t = F");
        return crank_nicolson(problem, *ev, options);
    }
    if (ev) {
        const bool periodic = !problem.periodic.empty();
        if (options.method == M::Auto && ev->time_order == 1 && ev->linear && !periodic) {
            bool steady = true;
            for (const auto* c : {&ev->alpha, &ev->beta, &ev->gamma}) steady = steady && !core::contains_variable(**c, ev->t);
            if (steady) return crank_nicolson(problem, *ev, options);
        }
        return method_of_lines(problem, *ev, options);
    }
    if (options.method == M::Lines) throw std::invalid_argument("the method of lines needs an evolution equation u_t = F or u_tt = F");
    if (kind.type == PdeType::Elliptic) return poisson(problem, options);
    throw std::invalid_argument("no method applies to " + problem.pde.toString() + " (" + kind.description + ")");
}

PdeSolution solve_pde(const std::string& text, const PdeSolveOptions& options) {
    return solve_pde(parse_pde(text, options.reading), options);
}

} // namespace diffeq
} // namespace cppmath
