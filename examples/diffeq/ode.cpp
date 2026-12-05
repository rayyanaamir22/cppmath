// ode: differential equations from the command line.
//
//   ./example_ode "y' = -2y; y(0) = 1"                  an initial value problem: y = exp(-2x)
//   ./example_ode "y'' + y = sin(x)"                     a general solution, with constants C₁, C₂
//   ./example_ode '\frac{dy}{dx} = x y \\ y(0) = 1'      LaTeX: read, and answered, in LaTeX
//   ./example_ode --to 20 "y'' = -sin(y); y(0) = 1; y'(0) = 0"   no exact method: integrated numerically to x = 20
//   ./example_ode --latex "y' = y^2"                     plain input, LaTeX output
//   ./example_ode                                        interactive: one problem per line, Ctrl-D to quit
#include <cstdlib>
#include <iostream>
#include <string>
#include "cppmath/core/parse/LatexParser.hpp"
#include "cppmath/core/parse/ParseError.hpp"
#include "cppmath/diffeq/solve.hpp"

using namespace cppmath;

namespace {
bool latex_output = false;
diffeq::OdeOptions options;

void run(const std::string& text) {
    try {
        const auto problem = diffeq::parse_problem(text, options.reading);
        const bool tex = latex_output || core::parse::looks_like_latex(text);
        std::cout << "  " << (tex ? problem.ode.toLatex() : problem.ode.toString()) << "   (order " << problem.ode.order
                  << (problem.ode.linear ? ", linear" : ", nonlinear") << ")\n";
        const auto answer = diffeq::solve_ode(problem, options);
        std::cout << "  => " << (tex ? answer.toLatex() : answer.toString()) << "\n";
        std::cout << "     (" << answer.method << (answer.verified ? "; checked by substitution" : "") << ")\n";
        for (const auto& note : answer.notes) std::cout << "     note: " << note << "\n";
    } catch (const core::parse::ParseError& error) {
        std::cout << "  " << text << "\n  can't read this: " << error.what() << "\n";
    } catch (const std::exception& error) {
        std::cout << "  can't solve this: " << error.what() << "\n";
    }
}
} // namespace

int main(int argc, char** argv) {
    int first = 1;
    while (first < argc) {
        const std::string flag = argv[first];
        if (flag == "--latex") {
            latex_output = true;
            first += 1;
        } else if (flag == "--to" && first + 1 < argc) {
            options.numeric_end = std::atof(argv[first + 1]);
            first += 2;
        } else {
            break;
        }
    }
    if (argc > first) {
        for (int i = first; i < argc; ++i) run(argv[i]);
        return 0;
    }
    std::cout << "Type a differential equation and its conditions, separated by ';' (Ctrl-D to quit). Examples:\n"
                 "  y' = -2y; y(0) = 1      y'' + y = sin(x)      y' = y^2      y'' = -sin(y); y(0) = 1; y'(0) = 0\n";
    std::string line;
    while (std::cout << "> " << std::flush, std::getline(std::cin, line)) run(line);
    std::cout << "\n";
    return 0;
}
