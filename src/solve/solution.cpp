#include "cppmath/solve/solution.hpp"
#include "cppmath/core/Printer.hpp"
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
    for (const auto& p : points)
        for (const auto& kv : p.values)
            if (!kv.second.is_exact()) return false;
    return true;
}

std::string SolutionSet::toString() const {
    switch (kind) {
        case Kind::None: return "no solution";
        case Kind::All: return "every value of " + join(variables) + " is a solution";
        case Kind::Parametric: {
            std::string out = join(free) + (free.size() == 1 ? " free" : " free");
            for (const auto& name : variables)
                if (in_terms.count(name)) out += "; " + name + " = " + core::pretty(*in_terms.at(name));
            return out;
        }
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
    return out;
}

} // namespace solve
} // namespace cppmath
