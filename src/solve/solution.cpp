#include "cppmath/solve/solution.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Variable.hpp"
#include <cmath>
#include "cppmath/utils/format.hpp"
#include <cstdio>

namespace cppmath {
namespace solve {

namespace {
std::string value_text(const Value& v) {
    if (v.is_exact()) return " = " + core::pretty(*v.exact);
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.12g", v.numeric);   // 12 digits: what a numerical root is good for
    std::string out = std::string(" ≈ ") + buf;
    if (v.is_complex()) {
        std::snprintf(buf, sizeof buf, "%.12g", std::fabs(v.imaginary));
        out += std::string(v.imaginary < 0 ? " - " : " + ") + buf + "i";
    }
    return out;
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
std::string latex_number(double x) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.12g", x);
    std::string number = buf;
    const std::size_t e = number.find('e');   // 1e-05 -> 1 \times 10^{-5}
    if (e != std::string::npos) number = number.substr(0, e) + " \\times 10^{" + std::to_string(std::stoi(number.substr(e + 1))) + "}";
    return number;
}
std::string latex_value(const Value& v) {
    if (v.is_exact()) return " = " + core::latex(*v.exact);
    std::string out = " \\approx " + latex_number(v.numeric);
    if (v.is_complex()) out += std::string(v.imaginary < 0 ? " - " : " + ") + latex_number(std::fabs(v.imaginary)) + "i";
    return out;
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

namespace {
bool is_one(const core::Expression& e) {
    auto* c = dynamic_cast<const core::Constant*>(&e);
    return c && c->value() == 1;
}
bool is_constant(const core::Expression& e) { return dynamic_cast<const core::Constant*>(&e) != nullptr; }
bool is_zero(const core::Expression& e) {
    auto* c = dynamic_cast<const core::Constant*>(&e);
    return c && c->value() == 0;
}
std::string number(double x) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.12g", x);
    return buf;
}
} // namespace

std::string ComplexValue::toString(const std::string& var) const {
    const bool negative = numeric.imag() < 0;
    std::string out;
    if (is_exact()) {
        // 2i, i, sqrt(3)*i; the real part is left out when it is 0
        const std::string size = core::pretty(*imag);
        const std::string im = is_one(*imag)        ? "i"
                               : is_constant(*imag) ? size + "i"
                               : size.find(' ') == std::string::npos ? size + "*i"
                                                                     : "(" + size + ")*i";   // (sqrt(3) / 2)*i
        out = var + " = ";
        if (!is_zero(*real)) out += core::pretty(*real) + (negative ? " - " : " + ") + im;
        else out += (negative ? "-" : "") + im;
    } else {
        out = var + " ≈ " + number(numeric.real()) + (negative ? " - " : " + ") + number(std::fabs(numeric.imag())) + "i";
    }
    if (multiplicity > 1) out += " (multiplicity " + std::to_string(multiplicity) + ")";
    return out;
}

std::string ComplexValue::toLatex(const std::string& var) const {
    const bool negative = numeric.imag() < 0;
    std::string out = core::latex(core::Variable(var));
    if (is_exact()) {
        const std::string im = is_one(*imag) ? "i" : is_constant(*imag) ? core::latex(*imag) + "i" : core::latex(*imag) + "\\,i";
        out += " = ";
        if (!is_zero(*real)) out += core::latex(*real) + (negative ? " - " : " + ") + im;
        else out += (negative ? "-" : "") + im;
    } else {
        out += " \\approx " + number(numeric.real()) + (negative ? " - " : " + ") + number(std::fabs(numeric.imag())) + "i";
    }
    if (multiplicity > 1) out += "\\ \\text{(multiplicity " + std::to_string(multiplicity) + ")}";
    return out;
}

Value ComplexValue::value() const {
    Value v;
    v.numeric = numeric.real();
    v.imaginary = numeric.imag();
    v.multiplicity = multiplicity;
    if (is_exact()) {   // re ± im i, real part first, as written by hand: 1 - sqrt(3) * i, -2 * i, i
        namespace b = core::build;
        const bool negative = numeric.imag() < 0;
        auto* c = dynamic_cast<const core::Constant*>(imag.get());
        core::ExprPtr im = c && c->value() == 1 ? b::imaginary() : b::mul(imag->clone(), b::imaginary());
        auto* r = dynamic_cast<const core::Constant*>(real.get());
        if (r && r->value() == 0) {
            if (!negative) v.exact = std::move(im);
            else if (c) v.exact = c->value() == 1 ? b::neg(b::imaginary()) : b::mul(b::num(-c->value()), b::imaginary());
            else v.exact = b::neg(std::move(im));
        } else {
            v.exact = negative ? b::sub(real->clone(), std::move(im)) : b::add(real->clone(), std::move(im));
        }
    }
    return v;
}

std::string SolutionSet::complexToString() const {
    std::string out;
    const std::string var = variables.empty() ? "x" : variables[0];
    for (const auto& c : complex) out += (out.empty() ? "" : " or ") + c.toString(var);
    return out;
}

std::string SolutionSet::complexToLatex() const {
    std::string out;
    const std::string var = variables.empty() ? "x" : variables[0];
    for (const auto& c : complex) out += (out.empty() ? "" : " \\quad\\text{or}\\quad ") + c.toLatex(var);
    return out;
}

} // namespace solve
} // namespace cppmath
