#include "cppmath/solve/problem.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/parse/ParseError.hpp"
#include <set>
#include <stdexcept>

namespace cppmath {
namespace solve {

Equation Equation::from(const core::Expression& expr) {
    if (expr.sort() == core::Sort::Real()) return {expr.clone(), core::build::num(0)};
    auto* a = dynamic_cast<const core::Apply*>(&expr);
    if (a && a->op().name() == "eq") return {a->args()[0]->clone(), a->args()[1]->clone()};
    throw std::invalid_argument("not an equation between real numbers: " + expr.toString());
}

core::ExprPtr Equation::difference() const { return core::simplify(*core::build::sub(lhs->clone(), rhs->clone())); }

std::vector<std::string> Equation::variables() const {
    std::set<std::string> names = core::free_variables(*lhs);
    const auto right = core::free_variables(*rhs);
    names.insert(right.begin(), right.end());
    return {names.begin(), names.end()};
}

std::string Equation::toString() const { return core::pretty(*lhs) + " = " + core::pretty(*rhs); }

std::vector<Equation> parse_equations(const std::string& text, const core::parse::SortDeclarations& declared) {
    std::vector<Equation> out;
    const core::parse::Parser parser;
    std::size_t start = 0, line = 1, column = 1;   // where the current statement begins
    for (std::size_t i = 0; i <= text.size(); ++i) {
        if (i < text.size() && text[i] != ';' && text[i] != '\n') continue;
        const std::string statement = text.substr(start, i - start);
        if (statement.find_first_not_of(" \t\r") != std::string::npos) {
            try {
                out.push_back(Equation::from(*parser.parse(statement, declared)));
            } catch (const core::parse::ParseError& error) {
                // Re-position the error in the whole text, so a caret points at the right place.
                const std::string what = error.what();
                const std::string message = what.substr(what.find(": ") + 2);
                core::parse::SourceSpan span = error.span();
                if (span.line == 1) span.column += column - 1;
                span.line += line - 1;
                span.offset += start;
                throw core::parse::ParseError(message, span);
            }
        }
        if (i < text.size()) {
            if (text[i] == '\n') { ++line; column = 1; }
            else column += i - start + 1;
        }
        start = i + 1;
    }
    return out;
}

} // namespace solve
} // namespace cppmath
