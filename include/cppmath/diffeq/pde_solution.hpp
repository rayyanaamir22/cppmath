#pragma once
#include "cppmath/diffeq/pde.hpp"
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace cppmath {
namespace diffeq {

/**
 * @brief Values of u on a rectangular grid: u(x_i, y_j) = values[j][i].
 *
 * For an evolution equation y is time (the grid's rows are snapshots u(·, t_j)); for an elliptic problem it is the
 * second space variable. Invariant: every row has x.size() values, and there are y.size() rows; x and y increase.
 */
struct GridSolution {
    std::vector<double> x;                    ///< the space nodes
    std::vector<double> y;                    ///< time levels (or the second space variable)
    std::vector<std::vector<double>> values;  ///< values[j][i] = u(x[i], y[j])

    /**
     * @brief u at a point by bilinear interpolation between the four surrounding grid values.
     * @throws std::out_of_range outside the grid.
     */
    double at(double x, double y) const;
};

/** @brief One part of a series term: coefficient(n) * mode(n, x, t). */
struct SeriesPart {
    ExprRef coefficient;            ///< the coefficient in closed form, an expression in n; null if numeric
    std::vector<double> numeric;    ///< otherwise its values for n = 1, 2, ..., by quadrature
    ExprRef mode;                   ///< the mode: an expression in n and the variables, e.g. exp(-n^2 pi^2 t) sin(n pi x)
};

/** @brief The form of a PDE's answer. */
enum class PdeForm {
    Exact,     ///< u = `solution`, in closed form
    Implicit,  ///< a relation `solution` that u satisfies (characteristics of a quasilinear equation)
    Series,    ///< u = `constant_term` + Σ_{n ≥ 1} Σ coefficient(n) mode(n), from separation of variables
    Grid       ///< values on a grid, from a numerical method
};

/**
 * @brief The solution of a PDE problem, with how it was found.
 *
 * `evaluate` gives u at a point whatever the form: it truncates a series, interpolates a grid, and solves an implicit
 * relation numerically.
 */
struct PdeSolution {
    PdeForm form = PdeForm::Exact;            ///< which fields hold the answer
    std::string dependent;                    ///< u
    std::vector<std::string> independents;    ///< x, t (or x, y)
    ExprRef solution;                         ///< Exact: u = this; Implicit: an equation in u and the variables
    std::string index = "n";                  ///< Series: the summation index
    ExprRef constant_term;                    ///< Series: a term outside the sum (the mean, for Neumann), or null
    std::vector<SeriesPart> series;           ///< Series: the parts of the n-th term
    std::optional<GridSolution> grid;         ///< Grid: the values
    std::optional<double> shock_time;         ///< characteristics: when the solution first breaks (they cross)
    std::string method;                       ///< e.g. "separation of variables", "method of lines (Dormand-Prince)"
    std::vector<std::string> notes;           ///< caveats
    bool verified = false;                    ///< the answer was checked against the PDE and the conditions

    /**
     * @brief u at a point, e.g. {{"x", 0.3}, {"t", 0.1}}; a series is summed to `terms` terms (at most the numeric
     *        coefficients computed).
     * @throws std::out_of_range if a variable is missing or the point is off the grid; std::invalid_argument if an
     *         implicit relation can't be solved there.
     */
    double evaluate(const std::map<std::string, double>& point, unsigned terms = 200) const;
    /** @brief `u = ...`, the relation, the series as sum(n, 1, inf, ...), or a few grid values (at the last time, or the middle row of an elliptic problem). */
    std::string toString() const;
    /** @brief The same in LaTeX. */
    std::string toLatex() const;
};

} // namespace diffeq
} // namespace cppmath
