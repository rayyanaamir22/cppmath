// pde: partial differential equations from the command line.
//
//   ./example_pde "u_t = u_xx; u(x, 0) = sin(pi*x); u(0, t) = 0; u(1, t) = 0"     heat: separation of variables
//   ./example_pde "u_t + 3*u_x = 0; u(x, 0) = exp(-x^2)"                          transport: characteristics
//   ./example_pde "u_t + u*u_x = 0; u(x, 0) = -x; x in [-1, 1]"                    Burgers: when the shock forms
//   ./example_pde --method lines "u_t = u_xx + u*(1 - u); u(x, 0) = 0.5; u_x(0, t) = 0; u_x(1, t) = 0"
//   ./example_pde --points 41 "u_xx + u_yy = 0; u(0, y) = 0; u(1, y) = y; u(x, 0) = 0; u(x, 1) = x"   Laplace, numerically
//   ./example_pde                                                                   interactive, one problem per line
// Flags: --method auto|exact|lines|cn, --points N (grid points per side), --to T (end time), --latex.
#include <cstdlib>
#include <iostream>
#include <string>
#include "cppmath/core/parse/LatexParser.hpp"
#include "cppmath/core/parse/ParseError.hpp"
#include "cppmath/diffeq/pde_solve.hpp"

using namespace cppmath;

namespace {
bool latex_output = false;
diffeq::PdeSolveOptions options;

void run(const std::string& text) {
    try {
        const auto problem = diffeq::parse_pde(text, options.reading);
        const bool tex = latex_output || core::parse::looks_like_latex(text);
        std::cout << "  " << (tex ? problem.pde.toLatex() : problem.pde.toString()) << "   (" << problem.pde.classify().description << ")\n";
        const auto answer = diffeq::solve_pde(problem, options);
        std::cout << "  => " << (tex ? answer.toLatex() : answer.toString()) << "\n";
        std::cout << "     (" << answer.method << (answer.verified ? "; checked against the equation and conditions" : "") << ")\n";
        for (const auto& note : answer.notes) std::cout << "     note: " << note << "\n";
    } catch (const core::parse::ParseError& error) {
        std::cout << "  " << text << "\n  can't read this: " << error.what() << "\n";
    } catch (const std::exception& error) {
        std::cout << "  can't solve this: " << error.what() << "\n";
    }
}
} // namespace

int main(int argc, char** argv) {
    using M = diffeq::PdeSolveOptions::Method;
    int first = 1;
    while (first < argc) {
        const std::string flag = argv[first];
        const bool has_value = first + 1 < argc;
        if (flag == "--latex") {
            latex_output = true;
            first += 1;
        } else if (flag == "--points" && has_value) {
            options.points = static_cast<std::size_t>(std::atoi(argv[first + 1]));
            first += 2;
        } else if (flag == "--to" && has_value) {
            options.end_time = std::atof(argv[first + 1]);
            first += 2;
        } else if (flag == "--method" && has_value) {
            const std::string m = argv[first + 1];
            options.method = m == "exact" ? M::Exact : m == "lines" ? M::Lines : m == "cn" ? M::CrankNicolson : M::Auto;
            first += 2;
        } else {
            break;
        }
    }
    if (argc > first) {
        for (int i = first; i < argc; ++i) run(argv[i]);
        return 0;
    }
    std::cout << "Type a PDE with its conditions, separated by ';' (Ctrl-D to quit). Examples:\n"
                 "  u_t = u_xx; u(x, 0) = sin(pi*x); u(0, t) = 0; u(1, t) = 0\n"
                 "  u_t + 3*u_x = 0; u(x, 0) = exp(-x^2)\n";
    std::string line;
    while (std::cout << "> " << std::flush, std::getline(std::cin, line)) run(line);
    std::cout << "\n";
    return 0;
}
