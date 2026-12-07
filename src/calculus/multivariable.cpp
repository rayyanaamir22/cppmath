#include "cppmath/calculus/multivariable.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include <stdexcept>
#include <string>

namespace cppmath {
namespace calculus {

namespace b = core::build;

ExpressionVector gradient(const core::Expression& f, const std::vector<std::string>& vars, const DerivativeRules& rules) {
    ExpressionVector out;
    out.reserve(vars.size());
    for (const auto& x : vars) out.push_back(differentiate(f, x, rules));
    return out;
}

ExpressionMatrix jacobian(const ExpressionVector& functions, const std::vector<std::string>& vars,
                          const DerivativeRules& rules) {
    ExpressionMatrix out;
    out.reserve(functions.size());
    for (const auto& f : functions) {
        if (!f) throw std::invalid_argument("jacobian: a function is null");
        out.push_back(gradient(*f, vars, rules));   // row i is the gradient of f_i
    }
    return out;
}

ExpressionMatrix hessian(const core::Expression& f, const std::vector<std::string>& vars, const DerivativeRules& rules) {
    const ExpressionVector first = gradient(f, vars, rules);
    const std::size_t n = vars.size();
    ExpressionMatrix out(n);
    for (auto& row : out) row.resize(n);   // rows of null entries (unique_ptr can't be copied into place)
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = i; j < n; ++j) {
            out[i][j] = differentiate(*first[i], vars[j], rules);
            if (j != i) out[j][i] = out[i][j]->clone();   // Clairaut: ∂²f/∂xᵢ∂xⱼ = ∂²f/∂xⱼ∂xᵢ
        }
    return out;
}

core::ExprPtr divergence(const ExpressionVector& field, const std::vector<std::string>& vars, const DerivativeRules& rules) {
    if (field.size() != vars.size())
        throw std::invalid_argument("divergence: a field of " + std::to_string(field.size()) + " components in " +
                                    std::to_string(vars.size()) + " variables");
    core::ExprPtr total;
    for (std::size_t i = 0; i < vars.size(); ++i) {
        core::ExprPtr d = differentiate(*field[i], vars[i], rules);
        total = total ? b::add(std::move(total), std::move(d)) : std::move(d);
    }
    return total ? core::simplify(*total) : b::num(0);
}

core::ExprPtr laplacian(const core::Expression& f, const std::vector<std::string>& vars, const DerivativeRules& rules) {
    return divergence(gradient(f, vars, rules), vars, rules);   // Δf = ∇·∇f
}

ExpressionVector curl(const ExpressionVector& field, const std::vector<std::string>& vars, const DerivativeRules& rules) {
    if (field.size() != 3 || vars.size() != 3)
        throw std::invalid_argument("curl: needs a field of 3 components in 3 variables");
    auto d = [&](std::size_t component, std::size_t var) { return differentiate(*field[component], vars[var], rules); };
    ExpressionVector out;
    out.push_back(core::simplify(*b::sub(d(2, 1), d(1, 2))));
    out.push_back(core::simplify(*b::sub(d(0, 2), d(2, 0))));
    out.push_back(core::simplify(*b::sub(d(1, 0), d(0, 1))));
    return out;
}

linalg::Vector evaluate(const ExpressionVector& v, const core::Environment<double>& point) {
    linalg::Vector out(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) out[i] = core::evaluate_real(*v[i], point);
    return out;
}

linalg::Matrix<double> evaluate(const ExpressionMatrix& m, const core::Environment<double>& point) {
    const std::size_t cols = m.empty() ? 0 : m[0].size();
    linalg::Matrix<double> out(m.size(), cols);
    for (std::size_t i = 0; i < m.size(); ++i) {
        if (m[i].size() != cols) throw std::invalid_argument("evaluate: the rows of the matrix have different lengths");
        for (std::size_t j = 0; j < cols; ++j) out(i, j) = core::evaluate_real(*m[i][j], point);
    }
    return out;
}

} // namespace calculus
} // namespace cppmath
