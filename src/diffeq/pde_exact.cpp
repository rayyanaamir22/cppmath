/**
 * @file pde_exact.cpp
 * @brief Exact methods for PDEs: characteristics (first order) and separation of variables (heat, wave, Laplace).
 */
#include "cppmath/diffeq/pde_solve.hpp"
#include "internal.hpp"
#include "cppmath/calculus/diff.hpp"
#include "cppmath/calculus/integrate.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/Variable.hpp"
#include "cppmath/diffeq/solve.hpp"
#include "cppmath/solve/solve.hpp"
#include "cppmath/utils/format.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <stdexcept>

namespace cppmath {
namespace diffeq {
namespace detail {

namespace {
using core::Expression;
using core::ExprPtr;
namespace b = core::build;

bool is_literal(const Expression& e, double v) {
    auto* c = dynamic_cast<const core::Constant*>(&e);
    return c && c->value() == v;
}
const core::Apply* as(const Expression& e, const char* name) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    return a && a->op().name() == name ? a : nullptr;
}
ExprPtr substitute(const Expression& e, const std::string& name, const Expression& value) {
    core::Substitution s;
    s.bind(name, value);
    return s.apply(e);
}
double eval_at(const Expression& e, const std::map<std::string, double>& point) {
    core::Environment<double> env;
    for (const auto& kv : point) env.bind(kv.first, kv.second);
    return core::evaluate_real(e, env);
}
bool constant_number(const Expression& e, double& v) {
    if (!core::free_variables(e).empty()) return false;
    try {
        v = core::evaluate_real(e);
        return std::isfinite(v);
    } catch (const std::exception&) {
        return false;
    }
}
// x - a, or x when a = 0.
ExprPtr shifted(const std::string& x, double a) {
    return a == 0 ? b::var(x) : core::simplify(*b::sub(b::var(x), b::num(a)));
}

// The residual of the PDE with u replaced by a candidate solution (each u_xt by the matching derivative).
ExprPtr plug(const Pde& pde, const Expression& u) {
    const ExprPtr f = pde.residual();
    core::Substitution s;
    s.bind(pde.dependent, u);
    for (const auto& name : core::free_variables(*f)) {
        if (name.compare(0, pde.dependent.size() + 1, pde.dependent + "_") != 0) continue;
        ExprPtr d = u.clone();
        for (std::size_t i = pde.dependent.size() + 1; i < name.size(); ++i) d = calculus::differentiate(*d, std::string(1, name[i]));
        s.bind(name, *d);
    }
    return s.apply(*f);
}

// Whether the residual vanishes at sample points of the domain (scaled by the size of u there).
bool satisfies(const Pde& pde, const Expression& u, const std::map<std::string, std::pair<double, double>>& box) {
    const ExprPtr r = plug(pde, u);
    int checked = 0;
    for (int k = 0; k < 7; ++k) {
        std::map<std::string, double> point;
        int j = 0;
        for (const auto& kv : box) {
            const double s = 0.13 + 0.11 * ((k + 3 * j++) % 7);   // spread over (0, 1)
            point[kv.first] = kv.second.first + s * (kv.second.second - kv.second.first);
        }
        try {
            const double res = eval_at(*r, point), size = std::fabs(eval_at(u, point));
            if (!std::isfinite(res)) continue;
            if (std::fabs(res) > 1e-7 * (1 + size)) return false;
            ++checked;
        } catch (const std::exception&) {
        }
    }
    return checked >= 3;
}

std::pair<double, double> finite_span(const PdeProblem& p, const std::string& v, double fallback_lo, double fallback_hi) {
    auto d = p.domain.find(v);
    double lo = fallback_lo, hi = fallback_hi;
    if (d != p.domain.end()) {
        if (std::isfinite(d->second.lo)) lo = d->second.lo;
        hi = std::isfinite(d->second.hi) ? d->second.hi : lo + (fallback_hi - fallback_lo);
    }
    return {lo, hi};
}

const PdeCondition* initial_condition(const PdeProblem& p, const std::string& t) {
    for (const auto& c : p.conditions)
        if (c.variable == t && c.derivative.empty()) return &c;
    return nullptr;
}

// Coefficients come out of the antiderivatives as nests like (1/(n pi))^2 (2/(n pi)). Rewritten with powers
// (division as ^-1, powers of products split), like terms gather into 4/(n^3 pi^3) - 4 (-1)^n/(n^3 pi^3).
ExprPtr to_powers(const Expression& e) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return e.clone();
    std::vector<ExprPtr> k;
    for (const auto& arg : a->args()) k.push_back(to_powers(*arg));
    const std::string& name = a->op().name();
    double m;
    if (name == "div") return to_powers(*b::mul(std::move(k[0]), b::pow(std::move(k[1]), b::num(-1))));
    if (name == "pow" && constant_number(*k[1], m)) {
        if (const auto* prod = as(*k[0], "mul"))
            return b::mul(to_powers(*b::pow(prod->args()[0]->clone(), k[1]->clone())), to_powers(*b::pow(prod->args()[1]->clone(), k[1]->clone())));
        if (const auto* inner = as(*k[0], "pow")) {
            double m2;
            if (constant_number(*inner->args()[1], m2)) return to_powers(*b::pow(inner->args()[0]->clone(), b::num(m * m2)));
        }
        if (const auto* neg = as(*k[0], "neg"); neg && m == std::floor(m)) {   // (-a)^k = (-1)^k a^k
            ExprPtr pa = to_powers(*b::pow(neg->args()[0]->clone(), b::num(m)));
            return std::fmod(std::fabs(m), 2) == 1 ? b::neg(std::move(pa)) : std::move(pa);
        }
    }
    return std::make_unique<core::Apply>(a->op(), std::move(k));
}

// Factors with negative whole exponents go under a fraction bar: 4 * n^(-3) * pi^(-3) is 4 / (n^3 pi^3).
ExprPtr from_powers(const Expression& e) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return e.clone();
    if (a->op().name() == "mul" || a->op().name() == "pow") {
        std::vector<ExprPtr> up, down;
        std::function<void(const Expression&)> walk = [&](const Expression& f) {
            if (const auto* m = as(f, "mul")) {
                walk(*m->args()[0]);
                walk(*m->args()[1]);
                return;
            }
            double k;
            if (const auto* p = as(f, "pow"); p && constant_number(*p->args()[1], k) && k < 0) {
                ExprPtr base = from_powers(*p->args()[0]);
                down.push_back(k == -1 ? std::move(base) : b::pow(std::move(base), b::num(-k)));
                return;
            }
            // Anything else: rebuild its arguments (calling from_powers on f itself would loop on a positive power).
            if (auto* fa = dynamic_cast<const core::Apply*>(&f)) {
                std::vector<ExprPtr> k;
                for (const auto& arg : fa->args()) k.push_back(from_powers(*arg));
                up.push_back(std::make_unique<core::Apply>(fa->op(), std::move(k)));
            } else {
                up.push_back(f.clone());
            }
        };
        walk(e);
        if (!down.empty()) {
            ExprPtr top = up.empty() ? b::num(1) : std::move(up[0]);
            for (std::size_t i = 1; i < up.size(); ++i) top = b::mul(std::move(top), std::move(up[i]));
            ExprPtr bottom = std::move(down[0]);
            for (std::size_t i = 1; i < down.size(); ++i) bottom = b::mul(std::move(bottom), std::move(down[i]));
            return b::div(std::move(top), std::move(bottom));
        }
    }
    std::vector<ExprPtr> k;
    for (const auto& arg : a->args()) k.push_back(from_powers(*arg));
    return std::make_unique<core::Apply>(a->op(), std::move(k));
}

// ---- Fourier coefficients ------------------------------------------------------------------------------------------

// For an integer n: sin(k n pi) = 0 and cos(k n pi) = (-1)^(k n), for an argument that is an integer multiple of n pi.
ExprPtr integer_rule(const Expression& e, const std::string& n) {
    return rewrite_tree(e, [&](const Expression& node) -> ExprPtr {
        const auto* s = as(node, "sin");
        const auto* c = as(node, "cos");
        if (!s && !c) return nullptr;
        const Expression& arg = *(s ? s : c)->args()[0];
        const auto vars = core::free_variables(arg);
        if (vars.size() != 1 || !vars.count(n)) return nullptr;
        double v1, v2;
        try {
            v1 = eval_at(arg, {{n, 1}});
            v2 = eval_at(arg, {{n, 2}});
        } catch (const std::exception&) {
            return nullptr;
        }
        const double m = v1 / M_PI;
        if (std::fabs(v2 - 2 * v1) > 1e-12 || std::fabs(m - std::round(m)) > 1e-12) return nullptr;
        if (s) return b::num(0);
        const long k = std::lround(m);
        if (k % 2 == 0) return b::num(1);
        return b::pow(b::neg(b::num(1)), k == 1 || k == -1 ? b::var(n) : b::mul(b::num(std::labs(k)), b::var(n)));
    });
}

// The coefficients of f in the modes sin(n pi (x - a) / L) (or cos, with a constant term) on [a, a + L].
struct Coefficients {
    bool finite = false;                 // f is a finite combination of the modes
    std::map<long, ExprPtr> terms;       // finite: n -> coefficient
    ExprPtr closed;                      // otherwise: the n-th coefficient in closed form, or null
    std::vector<double> numeric;         // otherwise, without a closed form: n = 1, 2, ...
    ExprPtr constant;                    // cosine series: the mean (null for sine series, or when 0)
    std::string how;                     // for the notes
};

// f as a finite combination: each term c * sin(m pi (x - a) / L) with m a positive integer (or c * cos, or c alone
// for a cosine series).
bool finite_expansion(const Expression& f, const std::string& x, double a, double L, bool cosine, Coefficients& out) {
    std::vector<std::pair<const Expression*, int>> terms;
    std::function<void(const Expression&, int)> split = [&](const Expression& e, int sign) {
        if (const auto* s = as(e, "add")) { split(*s->args()[0], sign); split(*s->args()[1], sign); }
        else if (const auto* s = as(e, "sub")) { split(*s->args()[0], sign); split(*s->args()[1], -sign); }
        else if (const auto* s = as(e, "neg")) split(*s->args()[0], -sign);
        else terms.emplace_back(&e, sign);
    };
    split(f, 1);
    for (const auto& t : terms) {
        if (is_literal(*t.first, 0)) continue;   // zero data: no modes at all
        // constant factors and at most one sin/cos of the variable
        ExprPtr coefficient = b::num(t.second);
        const core::Apply* wave = nullptr;
        std::function<bool(const Expression&)> walk = [&](const Expression& e) {
            if (const auto* m = as(e, "mul")) return walk(*m->args()[0]) && walk(*m->args()[1]);
            if (const auto* d = as(e, "div")) {
                if (core::contains_variable(*d->args()[1], x)) return false;
                coefficient = b::div(std::move(coefficient), d->args()[1]->clone());
                return walk(*d->args()[0]);
            }
            if (!core::contains_variable(e, x)) {
                coefficient = b::mul(std::move(coefficient), e.clone());
                return true;
            }
            const auto* w = as(e, cosine ? "cos" : "sin");
            if (!w || wave) return false;
            wave = w;
            return true;
        };
        if (!walk(*t.first)) return false;
        long m = 0;
        if (wave) {
            const Expression& arg = *wave->args()[0];
            ExprPtr slope;
            try {
                slope = calculus::differentiate(arg, x);
            } catch (const std::exception&) {
                return false;
            }
            double sl, at_a;
            if (!constant_number(*slope, sl)) return false;
            try {
                at_a = eval_at(arg, {{x, a}});
            } catch (const std::exception&) {
                return false;
            }
            const double mm = sl * L / M_PI;
            if (std::fabs(mm - std::round(mm)) > 1e-9 || std::fabs(at_a) > 1e-12) return false;
            m = std::lround(mm);
            if (m < 0) {   // sin(-m ...) = -sin(m ...); cos is even
                m = -m;
                if (!cosine) coefficient = b::neg(std::move(coefficient));
            }
            if (m == 0) return false;
        } else if (!cosine) {
            return false;   // a constant is not a sine mode
        }
        ExprPtr c = core::simplify(*coefficient);
        if (m == 0) out.constant = out.constant ? core::simplify(*b::add(out.constant->clone(), std::move(c))) : std::move(c);
        else out.terms[m] = out.terms.count(m) ? core::simplify(*b::add(out.terms[m]->clone(), std::move(c))) : std::move(c);
    }
    out.finite = true;
    out.how = "the data is a finite combination of the modes";
    return true;
}

double quadrature(const Expression& integrand, const std::string& x, double lo, double hi) {
    return core::evaluate_real(*b::integral(x, b::num(lo), b::num(hi), integrand.clone()));
}

Coefficients expand(const Expression& f_in, const std::string& x, double a, double L, bool cosine, unsigned terms) {
    const ExprPtr f = core::simplify(f_in);
    Coefficients out;
    if (finite_expansion(*f, x, a, L, cosine, out)) return out;
    out = Coefficients{};
    const std::string n = "n";
    const ExprPtr lam = core::simplify(*b::div(b::mul(b::var(n), b::pi()), b::num(L)));
    const ExprPtr phase = core::simplify(*b::mul(lam->clone(), shifted(x, a)));
    const ExprPtr mode = cosine ? b::cos(phase->clone()) : b::sin(phase->clone());
    const ExprPtr integrand = b::mul(f->clone(), mode->clone());
    if (cosine) {
        try {
            const ExprPtr F = calculus::antiderivative(*f, x);
            out.constant = core::simplify(*b::div(b::sub(substitute(*F, x, core::Constant(a + L)), substitute(*F, x, core::Constant(a))), b::num(L)));
        } catch (const std::exception&) {
            out.constant = b::num(quadrature(*f, x, a, a + L) / L);
        }
    }
    // Closed form: (2/L) [F(a + L) - F(a)], with the integer rule, checked against quadrature for n = 1..6.
    try {
        const ExprPtr F = calculus::antiderivative(*integrand, x);
        ExprPtr c = b::mul(b::div(b::num(2), b::num(L)),
                           b::sub(substitute(*F, x, core::Constant(a + L)), substitute(*F, x, core::Constant(a))));
        c = core::simplify(*integer_rule(*core::simplify(*c), n));
        ExprPtr gathered = core::simplify(*from_powers(*core::combine_like_terms(*to_powers(*c))));
        if (core::node_count(*gathered) < core::node_count(*c)) c = std::move(gathered);
        bool good = true;
        for (int k = 1; k <= 6 && good; ++k) {
            const double want = (2 / L) * quadrature(*substitute(*integrand, n, core::Constant(k)), x, a, a + L);
            double got;
            try {
                got = eval_at(*c, {{n, k}});
            } catch (const std::exception&) {
                good = false;
                break;
            }
            good = std::isfinite(got) && std::fabs(got - want) <= 1e-8 * (1 + std::fabs(want));
        }
        if (good) {
            out.closed = std::move(c);
            out.how = "coefficients in closed form, from antiderivatives";
            return out;
        }
    } catch (const std::exception&) {
    }
    // Numerically: f is sampled once on a fine grid, and every coefficient comes from the same samples by Simpson's
    // rule (at least 16 points per period of the highest mode). Evaluating f is the slow part, so this is far faster
    // than an adaptive integral per coefficient.
    const std::size_t panels = std::max<std::size_t>(4096, 16 * static_cast<std::size_t>(terms)) & ~std::size_t(1);
    const double h = L / panels;
    std::vector<double> fx(panels + 1), weight(panels + 1);
    for (std::size_t j = 0; j <= panels; ++j) {
        fx[j] = eval_at(*f, {{x, a + j * h}});
        weight[j] = (j == 0 || j == panels) ? 1 : (j % 2 ? 4 : 2);
    }
    for (unsigned k = 1; k <= terms; ++k) {
        double acc = 0;
        for (std::size_t j = 0; j <= panels; ++j) {
            const double phase = k * M_PI * (j * h) / L;
            acc += weight[j] * fx[j] * (cosine ? std::cos(phase) : std::sin(phase));
        }
        out.numeric.push_back((2 / L) * acc * h / 3);
    }
    out.how = "coefficients by numerical quadrature (Simpson's rule on " + std::to_string(panels) + " panels), " +
              std::to_string(terms) + " terms";
    return out;
}

// A series part from coefficients: closed form, or numbers (a finite combination becomes numbers too).
SeriesPart part(const Coefficients& c, ExprPtr mode, unsigned terms, ExprPtr scale = nullptr) {
    SeriesPart p;
    p.mode = ExprRef(std::move(mode));
    if (c.closed) {
        p.coefficient = ExprRef(scale ? core::simplify(*b::mul(c.closed->clone(), scale->clone())) : c.closed->clone());
        return p;
    }
    std::vector<double> values = c.numeric;
    if (c.finite) {
        long top = 0;
        for (const auto& kv : c.terms) top = std::max(top, kv.first);
        values.assign(static_cast<std::size_t>(std::max<long>(top, 1)), 0.0);
        for (const auto& kv : c.terms) values[kv.first - 1] = core::evaluate_real(*kv.second);
    }
    if (scale)
        for (std::size_t k = 0; k < values.size(); ++k) values[k] *= eval_at(*scale, {{"n", static_cast<double>(k + 1)}});
    (void)terms;
    p.numeric = std::move(values);
    return p;
}

// For finite coefficients, the exact sum of the modes.
ExprPtr finite_sum(const Coefficients& c, const Expression& mode, const ExprPtr& scale = nullptr) {
    ExprPtr out;
    for (const auto& kv : c.terms) {
        ExprPtr coefficient = kv.second->clone();
        if (scale) coefficient = b::mul(std::move(coefficient), substitute(*scale, "n", core::Constant(static_cast<double>(kv.first))));
        ExprPtr t = b::mul(std::move(coefficient), substitute(mode, "n", core::Constant(static_cast<double>(kv.first))));
        out = out ? b::add(std::move(out), std::move(t)) : std::move(t);
    }
    if (c.constant) out = out ? b::add(c.constant->clone(), std::move(out)) : c.constant->clone();
    return out ? std::move(out) : b::num(0);
}

ExprPtr tidy(const Expression& e) {
    ExprPtr plain = core::simplify(e);
    ExprPtr gathered = core::combine_like_terms(*plain);
    return core::node_count(*gathered) < core::node_count(*plain) ? std::move(gathered) : std::move(plain);
}

} // namespace

// ---- characteristics ------------------------------------------------------------------------------------------------

std::optional<PdeSolution> by_characteristics(const PdeProblem& p, const PdeSolveOptions& o) {
    const Pde& pde = p.pde;
    if (pde.order != 1 || pde.independents.size() != 2 || pde.independents[1] != "t") return std::nullopt;
    const std::string& x = pde.independents[0];
    const std::string t = "t";
    const std::string ux = subscripted(pde.dependent, {x}, pde.independents), ut = subscripted(pde.dependent, {t}, pde.independents);
    const ExprPtr f = pde.residual();
    const ExprPtr a = calculus::differentiate(*f, ut), bcoef = calculus::differentiate(*f, ux);
    for (const auto* e : {&a, &bcoef})
        if (core::contains_variable(**e, ut) || core::contains_variable(**e, ux)) return std::nullopt;
    const PdeCondition* init = initial_condition(p, t);
    if (!init) return std::nullopt;
    const double t0 = init->at;
    const ExprPtr elapsed = t0 == 0 ? b::var(t) : core::simplify(*b::sub(b::var(t), b::num(t0)));
    ExprPtr rest = substitute(*substitute(*f, ut, core::Constant(0)), ux, core::Constant(0));
    rest = core::simplify(*rest);

    PdeSolution out;
    out.dependent = pde.dependent;
    out.independents = pde.independents;
    const auto box = std::map<std::string, std::pair<double, double>>{
        {x, finite_span(p, x, -2, 2)}, {t, {t0, t0 + 1}}};

    if (pde.linear) {
        // a u_t + b u_x = c u + d
        const ExprPtr c = core::simplify(*b::neg(calculus::differentiate(*rest, pde.dependent)));
        const ExprPtr d = core::simplify(*b::neg(substitute(*rest, pde.dependent, core::Constant(0))));
        ExprPtr u;
        if (core::free_variables(*a).empty() && core::free_variables(*bcoef).empty() && core::free_variables(*c).empty() &&
            core::free_variables(*d).empty()) {
            // Straight characteristics x - (b/a)(t - t0) = const, along which a du/dt = c u + d.
            const ExprPtr speed = core::simplify(*b::div(bcoef->clone(), a->clone()));
            const ExprPtr xi = core::simplify(*b::sub(b::var(x), b::mul(speed->clone(), elapsed->clone())));
            const ExprPtr f0 = substitute(*init->value, x, *xi);
            if (is_literal(*c, 0)) {
                u = b::add(f0->clone(), b::div(b::mul(d->clone(), elapsed->clone()), a->clone()));
            } else {
                const ExprPtr shift = b::div(d->clone(), c->clone());
                u = b::sub(b::mul(b::add(f0->clone(), shift->clone()), b::exp(b::div(b::mul(c->clone(), elapsed->clone()), a->clone()))),
                           shift->clone());
            }
            out.method = "exact: characteristics (straight lines " + core::pretty(*xi) + " = constant)";
        } else if (is_literal(*c, 0) && is_literal(*d, 0)) {
            // Curved characteristics dx/dt = b/a: solved as an ODE for x(t), then traced back to t0.
            try {
                const ExprPtr rhs = core::simplify(*b::div(bcoef->clone(), a->clone()));
                if (core::contains_variable(*rhs, pde.dependent)) return std::nullopt;
                Problem curve;
                curve.ode = Ode::from(*b::eq(b::derivative(x, {t}), rhs->clone()), x, t);
                OdeOptions oo;
                oo.allow_numeric = false;
                const OdeSolution general = solve_ode(curve, oo);
                if (general.form != Form::Explicit || general.branches.size() != 1 || general.constants.size() != 1) return std::nullopt;
                const std::string C = general.constants[0];
                const auto found = isolate(*general.branches[0], *b::var(x), C);
                if (!found || found->size() != 1) return std::nullopt;
                const ExprPtr invariant = (*found)[0]->clone();   // C as a function of (x, t)
                // x at t0 on the characteristic through (x, t): X(t0; C) with C = the invariant of (x, t). (In that
                // order: setting t = t0 after putting in the invariant would also change the invariant's t.)
                const ExprPtr start = substitute(*substitute(*general.branches[0], t, core::Constant(t0)), C, *invariant);
                u = substitute(*init->value, x, *core::simplify(*start));
                out.method = "exact: characteristics (dx/dt = " + core::pretty(*rhs) + ", solved as an ODE)";
            } catch (const std::exception&) {
                return std::nullopt;
            }
        } else {
            return std::nullopt;
        }
        out.form = PdeForm::Exact;
        u = tidy(*u);
        out.verified = satisfies(pde, *u, box);
        out.solution = ExprRef(std::move(u));
        return out;
    }

    // Quasilinear u_t + s(u) u_x = 0: u is constant along x = x0 + s(f(x0)) (t - t0), so u = f(x - s(u)(t - t0)).
    if (!is_literal(*rest, 0)) return std::nullopt;
    const ExprPtr speed = core::simplify(*b::div(bcoef->clone(), a->clone()));
    for (const auto& v : core::free_variables(*speed))
        if (v != pde.dependent) return std::nullopt;
    out.form = PdeForm::Implicit;
    const ExprPtr moved = core::simplify(*b::sub(b::var(x), b::mul(speed->clone(), elapsed->clone())));
    out.solution = ExprRef(b::eq(b::var(pde.dependent), core::simplify(*substitute(*init->value, x, *moved))));
    out.method = "exact: characteristics, implicit (u is constant along each characteristic)";
    // The characteristics from x0 have speed g(x0) = s(f(x0)); they first cross at t0 - 1 / min g'(x0), if g' < 0.
    const ExprPtr g = substitute(*speed, pde.dependent, *init->value);
    const ExprPtr dg = calculus::differentiate(*g, x);
    const auto span = finite_span(p, x, -10, 10);
    double lowest = 0;
    for (int k = 0; k <= 4000; ++k) {
        const double x0 = span.first + (span.second - span.first) * k / 4000;
        try {
            const double v = eval_at(*dg, {{x, x0}});
            if (std::isfinite(v)) lowest = std::min(lowest, v);
        } catch (const std::exception&) {
        }
    }
    if (lowest < 0) {
        out.shock_time = t0 - 1 / lowest;
        out.notes.push_back("the characteristics first cross at t = " + utils::format_number(*out.shock_time) +
                            ": a shock forms, and the implicit solution holds only before it");
    }
    // Check: at points before the shock, u from the relation satisfies the PDE (by central differences).
    const double t_end = out.shock_time ? t0 + 0.5 * (*out.shock_time - t0) : t0 + 1;
    int checked = 0;
    bool good = true;
    for (int k = 0; k < 5 && good; ++k) {
        const double px = span.first + (span.second - span.first) * (0.2 + 0.15 * k), pt = t0 + (t_end - t0) * (0.2 + 0.15 * k);
        try {
            const double h = 1e-5;
            auto u_at = [&](double xx, double tt) { return out.evaluate({{x, xx}, {t, tt}}); };
            const double u0 = u_at(px, pt);
            const double u_t = (u_at(px, pt + h) - u_at(px, pt - h)) / (2 * h);
            const double u_x = (u_at(px + h, pt) - u_at(px - h, pt)) / (2 * h);
            const double s = eval_at(*speed, {{pde.dependent, u0}});
            good = std::fabs(u_t + s * u_x) <= 1e-5 * (1 + std::fabs(u_t) + std::fabs(s * u_x));
            ++checked;
        } catch (const std::exception&) {
        }
    }
    out.verified = good && checked >= 3;
    (void)o;
    return out;
}

// ---- separation of variables ----------------------------------------------------------------------------------------

std::optional<PdeSolution> by_separation(const PdeProblem& p, const PdeSolveOptions& o) {
    const Pde& pde = p.pde;
    PdeSolution out;
    out.form = PdeForm::Series;
    out.dependent = pde.dependent;
    out.independents = pde.independents;
    const std::string n = "n";
    auto homogeneous = [&](const std::string& v, double at, const std::vector<std::string>& d) {
        const PdeCondition* c = p.find(v, at, d);
        return c && is_literal(*core::simplify(*c->value), 0);
    };

    // Heat and wave on an interval.
    if (auto ev = as_evolution(pde)) {
        double alpha;
        if (!ev->linear || !constant_number(*ev->alpha, alpha) || alpha <= 0) return std::nullopt;
        for (const auto* e : {&ev->beta, &ev->gamma, &ev->delta, &ev->source})
            if (!is_literal(*core::simplify(**e), 0)) return std::nullopt;
        if (!p.periodic.empty()) return std::nullopt;
        auto dom = p.domain.find(ev->x);
        if (dom == p.domain.end() || !std::isfinite(dom->second.lo) || !std::isfinite(dom->second.hi)) return std::nullopt;
        const double a = dom->second.lo, L = dom->second.hi - a;
        bool cosine;
        if (homogeneous(ev->x, a, {}) && homogeneous(ev->x, a + L, {})) cosine = false;
        else if (ev->time_order == 1 && homogeneous(ev->x, a, {ev->x}) && homogeneous(ev->x, a + L, {ev->x})) cosine = true;
        else return std::nullopt;
        const PdeCondition* init = initial_condition(p, ev->t);
        if (!init) return std::nullopt;
        const double t0 = init->at;
        const ExprPtr elapsed = t0 == 0 ? b::var(ev->t) : core::simplify(*b::sub(b::var(ev->t), b::num(t0)));
        const ExprPtr lam = core::simplify(*b::div(b::mul(b::var(n), b::pi()), b::num(L)));
        const ExprPtr phi = cosine ? b::cos(core::simplify(*b::mul(lam->clone(), shifted(ev->x, a))))
                                   : b::sin(core::simplify(*b::mul(lam->clone(), shifted(ev->x, a))));
        const Coefficients fc = expand(*init->value, ev->x, a, L, cosine, o.terms);
        out.notes.push_back(fc.how);
        ExprPtr exact;
        if (ev->time_order == 1) {
            // u = Σ c_n e^{-alpha lam^2 (t - t0)} φ_n
            const ExprPtr mode = core::simplify(*b::mul(b::exp(b::neg(b::mul(b::mul(b::num(alpha), b::pow(lam->clone(), b::num(2))), elapsed->clone()))),
                                                         phi->clone()));
            if (fc.finite) exact = finite_sum(fc, *mode);
            else {
                out.series.push_back(part(fc, mode->clone(), o.terms));
                if (fc.constant && !is_literal(*core::simplify(*fc.constant), 0)) out.constant_term = ExprRef(fc.constant->clone());
            }
            out.method = std::string("exact: separation of variables (heat equation, ") + (cosine ? "insulated" : "fixed") + " ends)";
        } else {
            // u = Σ (A_n cos(c lam (t - t0)) + B_n / (c lam) sin(c lam (t - t0))) φ_n
            const PdeCondition* rate = p.find(ev->t, t0, {ev->t});
            const ExprPtr g = rate ? rate->value->clone() : b::num(0);
            if (!rate) out.notes.push_back("no condition on " + ev->ut + " at t = " + utils::format_number(t0) + ": taken to be 0");
            const Coefficients gc = expand(*g, ev->x, a, L, false, o.terms);
            const ExprPtr omega = core::simplify(*b::mul(b::num(std::sqrt(alpha)), lam->clone()));
            const ExprPtr cos_mode = core::simplify(*b::mul(b::cos(core::simplify(*b::mul(omega->clone(), elapsed->clone()))), phi->clone()));
            const ExprPtr sin_mode = core::simplify(*b::mul(b::sin(core::simplify(*b::mul(omega->clone(), elapsed->clone()))), phi->clone()));
            const ExprPtr inv_omega = core::simplify(*b::div(b::num(1), omega->clone()));
            if (fc.finite && gc.finite) {
                exact = b::add(finite_sum(fc, *cos_mode), finite_sum(gc, *sin_mode, inv_omega));
            } else {
                // A part with no modes at all (zero data, such as u_t(x, 0) = 0) is left out.
                if (!(fc.finite && fc.terms.empty())) out.series.push_back(part(fc, cos_mode->clone(), o.terms));
                if (!(gc.finite && gc.terms.empty())) out.series.push_back(part(gc, sin_mode->clone(), o.terms, inv_omega->clone()));
            }
            out.method = "exact: separation of variables (wave equation, fixed ends)";
        }
        // Checks: each mode satisfies the PDE and the ends; the solution matches the initial data.
        const auto box = std::map<std::string, std::pair<double, double>>{{ev->x, {a, a + L}}, {ev->t, {t0, t0 + 1}}};
        bool good = true;
        const ExprPtr any_mode = ev->time_order == 1 ? core::simplify(*b::mul(b::exp(b::neg(b::mul(b::mul(b::num(alpha), b::pow(lam->clone(), b::num(2))), elapsed->clone()))), phi->clone()))
                                                     : core::simplify(*b::mul(b::cos(core::simplify(*b::mul(b::num(std::sqrt(alpha)), b::mul(lam->clone(), elapsed->clone())))), phi->clone()));
        for (int k = 1; k <= 3 && good; ++k) good = satisfies(pde, *substitute(*any_mode, n, core::Constant(k)), box);
        if (exact) {
            out.form = PdeForm::Exact;
            out.series.clear();
            out.solution = ExprRef(tidy(*exact));
            good = good && satisfies(pde, *out.solution, box);
        }
        // The series must reproduce the initial data inside the interval. Where the data doesn't meet the boundary
        // conditions (u(x, 0) = x with u(1, t) = 0) the series converges like 1/n, so the test is loose (1e-2).
        for (int k = 1; k <= 4 && good; ++k) {
            const double px = a + L * (0.15 + 0.2 * k);
            const double want = eval_at(*init->value, {{ev->x, px}});
            const double got = out.evaluate({{ev->x, px}, {ev->t, t0}}, 2000);
            good = std::fabs(want - got) <= 1e-2 * (1 + std::fabs(want));
        }
        if (!cosine && !exact) {
            const double ends = std::fabs(eval_at(*init->value, {{ev->x, a}})) + std::fabs(eval_at(*init->value, {{ev->x, a + L}}));
            if (ends > 1e-12)
                out.notes.push_back("the initial data isn't 0 at the ends, as the boundary conditions are: the series converges "
                                    "slowly there (like 1/n, with Gibbs overshoot)");
        }
        out.verified = good;
        return out;
    }

    // Laplace's equation on a rectangle, with one nonzero side.
    if (pde.independents.size() != 2 || pde.order != 2 || !pde.linear) return std::nullopt;
    const std::string X = pde.independents[0], Y = pde.independents[1];
    const ExprPtr f = pde.residual();
    const ExprPtr laplacian = b::add(b::var(subscripted(pde.dependent, {X, X}, pde.independents)),
                                     b::var(subscripted(pde.dependent, {Y, Y}, pde.independents)));
    if (!is_literal(*core::simplify(*b::sub(f->clone(), laplacian->clone())), 0) &&
        !is_literal(*core::simplify(*b::add(f->clone(), laplacian->clone())), 0))
        return std::nullopt;
    auto bounded = [&](const std::string& v) {
        auto d = p.domain.find(v);
        return d != p.domain.end() && std::isfinite(d->second.lo) && std::isfinite(d->second.hi);
    };
    if (!bounded(X) || !bounded(Y)) return std::nullopt;
    struct Side {
        std::string var;
        double at;
        const PdeCondition* c;
    };
    std::vector<Side> sides;
    for (const auto& v : {X, Y})
        for (double at : {p.domain.at(v).lo, p.domain.at(v).hi}) sides.push_back({v, at, p.find(v, at, {})});
    const Side* hot = nullptr;
    for (const auto& s : sides) {
        if (!s.c) return std::nullopt;
        if (!is_literal(*core::simplify(*s.c->value), 0)) {
            if (hot) return std::nullopt;   // two nonzero sides: a sum of two such problems (not done here)
            hot = &s;
        }
    }
    if (!hot) {
        out.form = PdeForm::Exact;
        out.solution = ExprRef(b::num(0));
        out.method = "exact: zero boundary values give u = 0";
        out.verified = true;
        return out;
    }
    // The modes run along the other variable s, on [s0, s0 + L]; across, sinh(lam (v - v_far)) / sinh(lam (v_hot - v_far)).
    const std::string across = hot->var, along = across == X ? Y : X;
    const double s0 = p.domain.at(along).lo, L = p.domain.at(along).hi - s0;
    const double far = hot->at == p.domain.at(across).lo ? p.domain.at(across).hi : p.domain.at(across).lo;
    const ExprPtr lam = core::simplify(*b::div(b::mul(b::var(n), b::pi()), b::num(L)));
    const ExprPtr phi = b::sin(core::simplify(*b::mul(lam->clone(), shifted(along, s0))));
    const ExprPtr mode = core::simplify(*b::mul(b::div(b::sinh(core::simplify(*b::mul(lam->clone(), shifted(across, far)))),
                                                       b::sinh(core::simplify(*b::mul(lam->clone(), b::num(hot->at - far))))),
                                                phi->clone()));
    const Coefficients c = expand(*hot->c->value, along, s0, L, false, o.terms);
    out.notes.push_back(c.how);
    if (c.finite) {
        out.form = PdeForm::Exact;
        out.solution = ExprRef(tidy(*finite_sum(c, *mode)));
    } else {
        out.series.push_back(part(c, mode->clone(), o.terms));
    }
    out.method = "exact: separation of variables (Laplace's equation on a rectangle)";
    const auto box = std::map<std::string, std::pair<double, double>>{{X, {p.domain.at(X).lo, p.domain.at(X).hi}},
                                                                     {Y, {p.domain.at(Y).lo, p.domain.at(Y).hi}}};
    bool good = true;
    for (int k = 1; k <= 3 && good; ++k) good = satisfies(pde, *substitute(*mode, n, core::Constant(k)), box);
    for (int k = 1; k <= 4 && good; ++k) {
        const double ps = s0 + L * (0.15 + 0.2 * k);
        const double want = eval_at(*hot->c->value, {{along, ps}});
        const double got = out.evaluate({{along, ps}, {across, hot->at}}, 2000);
        good = std::fabs(want - got) <= 1e-2 * (1 + std::fabs(want));
    }
    out.verified = good;
    return out;
}

} // namespace detail
} // namespace diffeq
} // namespace cppmath
