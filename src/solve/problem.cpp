#include "cppmath/solve/problem.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Apply.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/parse/LatexParser.hpp"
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

std::string Equation::toLatex() const { return core::latex(*lhs) + " = " + core::latex(*rhs); }

namespace {
// LaTeX that only lays the equations out: environments and alignment marks. Blanked with spaces rather than removed, so
// positions in error messages still point into the original text.
std::string blank_layout(std::string text) {
    for (const char* env : {"\\begin{", "\\end{"})
        for (std::size_t at = text.find(env); at != std::string::npos; at = text.find(env, at)) {
            const std::size_t close = text.find('}', at);
            if (close == std::string::npos) break;
            for (std::size_t k = at; k <= close; ++k) text[k] = ' ';
        }
    for (char& c : text)
        if (c == '&') c = ' ';
    return text;
}
} // namespace

std::vector<Equation> parse_equations(const std::string& raw, const core::parse::SortDeclarations& declared, Syntax syntax) {
    const bool latex = syntax == Syntax::Latex || (syntax == Syntax::Auto && core::parse::looks_like_latex(raw));
    const std::string text = latex ? blank_layout(raw) : raw;
    std::vector<Equation> out;
    const core::parse::Parser parser;
    const core::parse::LatexParser latex_parser;
    std::size_t start = 0, line = 1, column = 1;   // where the current statement begins
    for (std::size_t i = 0; i <= text.size(); ++i) {
        // statements end at ';', a new line, or (in LaTeX) a line break '\\'
        const bool line_break = latex && i + 1 < text.size() && text[i] == '\\' && text[i + 1] == '\\';
        if (i < text.size() && text[i] != ';' && text[i] != '\n' && !line_break) continue;
        const std::string statement = text.substr(start, i - start);
        if (statement.find_first_not_of(" \t\r$") != std::string::npos) {
            try {
                out.push_back(Equation::from(*(latex ? latex_parser.parse(statement, declared) : parser.parse(statement, declared))));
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
        const std::size_t width = line_break ? 2 : 1;
        if (i < text.size()) {
            if (text[i] == '\n') { ++line; column = 1; }
            else column += i - start + width;
        }
        start = i + width;
        if (line_break) ++i;
    }
    return out;
}

} // namespace solve
} // namespace cppmath
