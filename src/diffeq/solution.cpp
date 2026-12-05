#include "cppmath/diffeq/solution.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Variable.hpp"
#include <cstdio>

namespace cppmath {
namespace diffeq {

namespace {
// A few evenly spaced rows of a trajectory: x and y.
std::vector<std::pair<double, double>> rows(const numerics::Trajectory& t, int count = 6) {
    std::vector<std::pair<double, double>> out;
    const double a = t.times.front(), b = t.times.back();
    for (int i = 0; i < count; ++i) {
        const double x = a + (b - a) * i / (count - 1);
        out.emplace_back(x, t.at(x)[0]);
    }
    return out;
}

std::string number(double v) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.6g", v + 0.0);
    return buf;
}
} // namespace

std::string OdeSolution::toString() const {
    switch (form) {
        case Form::Explicit: {
            std::string out;
            for (const auto& b : branches) out += (out.empty() ? "" : " or ") + dependent + " = " + core::pretty(*b);
            return out;
        }
        case Form::Implicit: return core::pretty(*relation);
        case Form::Numeric: {
            std::string out;
            for (const auto& r : rows(*trajectory))
                out += (out.empty() ? "" : "; ") + dependent + "(" + number(r.first) + ") ≈ " + number(r.second);
            return out;
        }
    }
    return "";
}

std::string OdeSolution::toLatex() const {
    const std::string y = core::latex(core::Variable(dependent));
    switch (form) {
        case Form::Explicit: {
            std::string out;
            for (const auto& b : branches) out += (out.empty() ? "" : " \\quad\\text{or}\\quad ") + y + " = " + core::latex(*b);
            return out;
        }
        case Form::Implicit: return core::latex(*relation);
        case Form::Numeric: {
            std::string out;
            for (const auto& r : rows(*trajectory))
                out += (out.empty() ? "" : ",\\; ") + y + "\\left(" + number(r.first) + "\\right) \\approx " + number(r.second);
            return out;
        }
    }
    return "";
}

} // namespace diffeq
} // namespace cppmath
