#include "cppmath/solve/solution.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Variable.hpp"
#include "cppmath/utils/format.hpp"
#include <cstdio>

namespace cppmath {
namespace solve {

namespace {
std::string value_text(const Value& v) {
    if (v.is_exact()) return " = " + core::pretty(*v.exact);
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.12g", v.numeric);   // 12 digits: what a numerical root is good for
    return std::string(" ≈ ") + buf;
}

std::string join(const std::vector<std::string>& names) {
    std::string out;
    for (const auto& n : names) out += (out.empty() ? "" : ", ") + n;
    return out;
}
} // namespace

bool SolutionSet::is_exact() const {
    for (const auto& b : cases)
        if (!b.answer->is_exact()) return false;
    for (const auto& p : points)
        for (const auto& kv : p.values)
            if (!kv.second.is_exact()) return false;
    return true;
}

std::string SolutionSet::toString() const {
    switch (kind) {
        case Kind::None: return "no solution";
        case Kind::All: return variables.empty() ? "always true" : "every value of " + join(variables) + " is a solution";
        case Kind::Parametric: {
            std::string out = join(free) + (free.size() == 1 ? " free" : " free");
            for (const auto& name : variables)
                if (in_terms.count(name)) out += "; " + name + " = " + core::pretty(*in_terms.at(name));
            return out;
        }
        case Kind::Cases: {
            std::string out;
            for (const auto& b : cases)
                out += (out.empty() ? "" : "; ") + std::string("if ") + core::pretty(*b.condition) + ": " + b.answer->toString();
            return out;
        }
        case Kind::Condition: return core::pretty(*condition);
        case Kind::Finite: break;
    }
    if (points.empty()) return "no solution found";
    std::string out;
    for (const auto& p : points) {
        std::string one;
        for (const auto& name : variables) {
            const Value& v = p.values.at(name);
            one += (one.empty() ? "" : ", ") + name + value_text(v);
            if (v.multiplicity > 1) one += " (multiplicity " + std::to_string(v.multiplicity) + ")";
        }
        out += (out.empty() ? "" : " or ") + one;
    }
    if (!integers.empty()) out += " (" + join(integers) + (integers.size() == 1 ? " an integer)" : " integers)");
    return out;
}

namespace {
std::string latex_value(const Value& v) {
    if (v.is_exact()) return " = " + core::latex(*v.exact);
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.12g", v.numeric);
    std::string number = buf;
    const std::size_t e = number.find('e');   // 1e-05 -> 1 \times 10^{-5}
    if (e != std::string::npos) number = number.substr(0, e) + " \\times 10^{" + std::to_string(std::stoi(number.substr(e + 1))) + "}";
    return " \\approx " + number;
}
std::string latex_names(const std::vector<std::string>& names) {
    std::string out;
    for (const auto& n : names) out += (out.empty() ? "" : ", ") + core::latex(core::Variable(n));
    return out;
}
} // namespace

std::string SolutionSet::toLatex() const {
    switch (kind) {
        case Kind::None: return "\\text{no solution}";
        case Kind::All: return variables.empty() ? "\\text{always true}" : "\\text{every } " + latex_names(variables);
        case Kind::Parametric: {
            std::string out = latex_names(free) + " \\text{ free}";
            for (const auto& name : variables)
                if (in_terms.count(name)) out += ",\\quad " + core::latex(core::Variable(name)) + " = " + core::latex(*in_terms.at(name));
            return out;
        }
        case Kind::Cases: {
            std::string out = "\\begin{cases} ";
            for (std::size_t i = 0; i < cases.size(); ++i)
                out += (i ? " \\\\ " : "") + cases[i].answer->toLatex() + " & \\text{if } " + core::latex(*cases[i].condition);
            return out + " \\end{cases}";
        }
        case Kind::Condition: return core::latex(*condition);
        case Kind::Finite: break;
    }
    if (points.empty()) return "\\text{no solution found}";
    std::string out;
    for (const auto& p : points) {
        std::string one;
        for (const auto& name : variables) {
            const Value& v = p.values.at(name);
            one += (one.empty() ? "" : ",\\; ") + core::latex(core::Variable(name)) + latex_value(v);
            if (v.multiplicity > 1) one += "\\ \\text{(multiplicity " + std::to_string(v.multiplicity) + ")}";
        }
        out += (out.empty() ? "" : " \\quad\\text{or}\\quad ") + one;
    }
    if (!integers.empty()) out += ",\\quad " + latex_names(integers) + " \\in \\mathbb{Z}";
    return out;
}

} // namespace solve
} // namespace cppmath
