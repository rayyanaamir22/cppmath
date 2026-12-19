#include "cppmath/linalg/banded.hpp"
#include <cmath>
#include <stdexcept>
#include <string>

namespace cppmath {
namespace linalg {

std::vector<double> solve_tridiagonal(const std::vector<double>& lower, const std::vector<double>& diag,
                                      const std::vector<double>& upper, const std::vector<double>& rhs) {
    const std::size_t n = diag.size();
    if (n == 0 || lower.size() != n || upper.size() != n || rhs.size() != n)
        throw std::invalid_argument("solve_tridiagonal: the diagonals and right side must have the same, nonzero size");
    // Forward sweep: eliminate the lower diagonal, keeping the modified upper diagonal c' and right side d'.
    std::vector<double> c(n), d(n);
    double pivot = diag[0];
    if (pivot == 0) throw std::domain_error("solve_tridiagonal: zero pivot in row 0");
    c[0] = upper[0] / pivot;
    d[0] = rhs[0] / pivot;
    for (std::size_t i = 1; i < n; ++i) {
        pivot = diag[i] - lower[i] * c[i - 1];
        if (pivot == 0) throw std::domain_error("solve_tridiagonal: zero pivot in row " + std::to_string(i));
        c[i] = i + 1 < n ? upper[i] / pivot : 0.0;
        d[i] = (rhs[i] - lower[i] * d[i - 1]) / pivot;
    }
    // Back substitution.
    std::vector<double> x(n);
    x[n - 1] = d[n - 1];
    for (std::size_t i = n - 1; i-- > 0;) x[i] = d[i] - c[i] * x[i + 1];
    return x;
}

} // namespace linalg
} // namespace cppmath
