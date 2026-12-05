// solve: the symbolic engine from the command line.
//
//   ./example_solve "x^2 = 2"                     one equation
//   ./example_solve "2x + y = 1; x - y = 2"       a system: separate equations with ';'
//   ./example_solve "\frac{1}{x} = 5"            LaTeX: read, and answered, in LaTeX
//   ./example_solve --latex "x^2 = 2"             plain input, LaTeX output
//   ./example_solve                               interactive: one problem per line, Ctrl-D to quit
#include <iostream>
#include <string>
#include "cppmath/core/parse/LatexParser.hpp"
#include "cppmath/core/parse/ParseError.hpp"
#include "cppmath/solve/solve.hpp"

using namespace cppmath;

namespace {
bool latex_output = false;

// Prints the answer, how it was found, and any caveats; or where the input went wrong. LaTeX input gets LaTeX output.
void run(const std::string& text) {
    try {
        const auto equations = solve::parse_equations(text);
        if (equations.empty()) return;
        const bool tex = latex_output || core::parse::looks_like_latex(text);
        for (const auto& e : equations) std::cout << "  " << (tex ? e.toLatex() : e.toString()) << "\n";
        const auto answer = solve::solve(equations);
        std::cout << "  => " << (tex ? answer.toLatex() : answer.toString()) << "\n";
        std::cout << "     (" << answer.method << ")\n";
        for (const auto& note : answer.notes) std::cout << "     note: " << note << "\n";
    } catch (const core::parse::ParseError& error) {
        // Point at the problem: the caret goes under the column the parser reports (bytes, so ASCII lines line up).
        const auto& span = error.span();
        std::size_t start = 0;
        for (std::size_t line = 1; line < span.line; ++line) start = text.find('\n', start) + 1;
        std::cout << "  " << text.substr(start, text.find('\n', start) - start) << "\n  "
                  << std::string(span.column - 1, ' ') << "^ " << error.what() << "\n";
    } catch (const std::exception& error) {
        std::cout << "  can't solve this: " << error.what() << "\n";
    }
}
}

int main(int argc, char** argv) {
    int first = 1;
    if (argc > 1 && std::string(argv[1]) == "--latex") {
        latex_output = true;
        first = 2;
    }
    if (argc > first) {
        for (int i = first; i < argc; ++i) run(argv[i]);
        return 0;
    }
    std::cout << "Type an equation, or several separated by ';' (Ctrl-D to quit). Examples:\n"
                 "  x^2 - x - 1 = 0      2x + y = 1; x - y = 2      cos(x) = x      \\frac{1}{x} = 5\n";
    std::string line;
    while (std::cout << "> " << std::flush, std::getline(std::cin, line)) run(line);
    std::cout << "\n";
    return 0;
}
