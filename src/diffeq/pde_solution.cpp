#include "cppmath/diffeq/pde_solution.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/Variable.hpp"
#include "cppmath/numerics/root.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace cppmath {
namespace diffeq {

namespace b = core::build;

double GridSolution::at(double px, double py) const {
    auto locate = [](const std::vector<double>& axis, double v, const char* name) {
        if (axis.empty() || v < axis.front() - 1e-12 || v > axis.back() + 1e-12)
            throw std::out_of_range(std::string("GridSolution::at: ") + name + " is off the grid");
        if (axis.size() == 1) return std::make_pair<std::size_t, double>(0, 0.0);
        std::size_t i = static_cast<std::size_t>(std::upper_bound(axis.begin(), axis.end(), v) - axis.begin());
        i = std::min(std::max<std::size_t>(i, 1), axis.size() - 1) - 1;
        const double s = (v - axis[i]) / (axis[i + 1] - axis[i]);
        return std::make_pair(i, std::min(1.0, std::max(0.0, s)));
    };
    const auto [i, sx] = locate(x, px, "x");
    const auto [j, sy] = locate(y, py, "y");
    const std::size_t i1 = std::min(i + 1, x.size() - 1), j1 = std::min(j + 1, y.size() - 1);
    const double low = values[j][i] * (1 - sx) + values[j][i1] * sx;
    const double high = values[j1][i] * (1 - sx) + values[j1][i1] * sx;
    return low * (1 - sy) + high * sy;
}

namespace {
core::Environment<double> environment(const std::map<std::string, double>& point) {
    core::Environment<double> env;
    for (const auto& kv : point) env.bind(kv.first, kv.second);
    return env;
}

// The series as an expression: constant + sum(n, 1, inf, part1 + part2 + ...), with b_n for numeric coefficients.
core::ExprPtr series_expression(const PdeSolution& s) {
    core::ExprPtr term;
    for (std::size_t k = 0; k < s.series.size(); ++k) {
        const auto& part = s.series[k];
        core::ExprPtr c = part.coefficient ? part.coefficient->clone()
                                           : b::var(std::string(k == 0 ? "b" : "a") + "_" + s.index);
        core::ExprPtr t = core::simplify(*b::mul(std::move(c), part.mode->clone()));
        term = term ? b::add(std::move(term), std::move(t)) : std::move(t);
    }
    core::ExprPtr sum = b::sum(s.index, b::num(1), b::infinity(), std::move(term));
    return s.constant_term ? b::add(s.constant_term->clone(), std::move(sum)) : std::move(sum);
}

std::string number(double v) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.6g", v + 0.0);
    return buf;
}
} // namespace

double PdeSolution::evaluate(const std::map<std::string, double>& point, unsigned terms) const {
    for (const auto& v : independents)
        if (!point.count(v)) throw std::out_of_range("PdeSolution::evaluate: no value for " + v);
    switch (form) {
        case PdeForm::Exact: return core::evaluate_real(*solution, environment(point));
        case PdeForm::Grid: return grid->at(point.at(independents[0]), point.at(independents[1]));
        case PdeForm::Implicit: {
            // u - rhs(u) = 0 for the relation u = rhs: solved for u by bracketing around 0.
            const auto* eq = dynamic_cast<const core::Apply*>(solution.get());
            const auto f = [&](double u) {
                auto env = environment(point);
                env.bind(dependent, u);
                return core::evaluate_real(*eq->args()[0], env) - core::evaluate_real(*eq->args()[1], env);
            };
            const auto brackets = numerics::sign_changes(f, -100, 100, 4000);
            if (brackets.empty()) throw std::invalid_argument("PdeSolution::evaluate: the relation has no root here");
            return numerics::brent(f, brackets.front().first, brackets.front().second);
        }
        case PdeForm::Series: {
            auto env = environment(point);
            double sum = constant_term ? core::evaluate_real(*constant_term, env) : 0.0;
            for (unsigned n = 1; n <= terms; ++n) {
                env.bind(index, n);
                for (const auto& part : series) {
                    double c;
                    if (part.coefficient) c = core::evaluate_real(*part.coefficient, env);
                    else if (n <= part.numeric.size()) c = part.numeric[n - 1];
                    else continue;
                    if (c != 0) sum += c * core::evaluate_real(*part.mode, env);
                }
            }
            return sum;
        }
    }
    return 0;
}

std::string PdeSolution::toString() const {
    switch (form) {
        case PdeForm::Exact: return dependent + " = " + core::pretty(*solution);
        case PdeForm::Implicit: return core::pretty(*solution);
        case PdeForm::Series: return dependent + " = " + core::pretty(*series_expression(*this));
        case PdeForm::Grid: {
            std::string out;
            // the last time level, or for an elliptic problem the middle row (the edges are the boundary data)
            const double last = independents.size() > 1 && independents[1] == "t" ? grid->y.back()
                                                                                  : grid->y[grid->y.size() / 2];
            for (int k = 0; k <= 4; ++k) {
                const double px = grid->x.front() + (grid->x.back() - grid->x.front()) * k / 4;
                out += (out.empty() ? "" : "; ") + dependent + "(" + number(px) + ", " + number(last) + ") ≈ " + number(grid->at(px, last));
            }
            return out;
        }
    }
    return "";
}

std::string PdeSolution::toLatex() const {
    const std::string u = core::latex(core::Variable(dependent));
    switch (form) {
        case PdeForm::Exact: return u + " = " + core::latex(*solution);
        case PdeForm::Implicit: return core::latex(*solution);
        case PdeForm::Series: return u + " = " + core::latex(*series_expression(*this));
        case PdeForm::Grid: {
            std::string out;
            // the last time level, or for an elliptic problem the middle row (the edges are the boundary data)
            const double last = independents.size() > 1 && independents[1] == "t" ? grid->y.back()
                                                                                  : grid->y[grid->y.size() / 2];
            for (int k = 0; k <= 4; ++k) {
                const double px = grid->x.front() + (grid->x.back() - grid->x.front()) * k / 4;
                out += (out.empty() ? "" : ",\\; ") + u + "\\left(" + number(px) + ", " + number(last) + "\\right) \\approx " +
                       number(grid->at(px, last));
            }
            return out;
        }
    }
    return "";
}

} // namespace diffeq
} // namespace cppmath
