/**
 * @file solve.cpp
 * @brief The solver: classify the equations, then hand them to the module that can solve them.
 */
#include "cppmath/solve/solve.hpp"
#include "cppmath/algebra/expression.hpp"
#include "cppmath/algebra/factor_rational.hpp"
#include "cppmath/algebra/roots.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Fold.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/numerics/expression.hpp"
#include "cppmath/utils/format.hpp"
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

namespace cppmath {
namespace solve {

namespace {
using core::ExprPtr;
using number_theory::BigInteger;
using number_theory::BigRational;
namespace b = core::build;

// ---- exact numbers as expressions ------------------------------------------------------------------

// A non-negative integer as an exact expression. Doubles hold integers exactly only up to 2^53, so a larger one is
// written in base 10^15, Horner style: ((d2 * 10^15) + d1) * 10^15 + d0.
ExprPtr natural(const BigInteger& n) {
    const BigInteger base("1000000000000000");
    if (n < base) return b::num(static_cast<double>(n.to_long_long()));
    const auto qr = n.divmod(base);
    ExprPtr high = b::mul(natural(qr.first), b::pow(b::num(10), b::num(15)));
    return qr.second.is_zero() ? std::move(high) : b::add(std::move(high), natural(qr.second));
}

ExprPtr integer(const BigInteger& n) { return n.sign() < 0 ? b::neg(natural(-n)) : natural(n); }

ExprPtr rational(const BigRational& q) {
    if (q.is_integer()) return integer(q.numerator());
    ExprPtr fraction = b::div(natural(q.numerator().abs()), natural(q.denominator()));
    return q.sign() < 0 ? b::neg(std::move(fraction)) : std::move(fraction);
}

// The text of a polynomial with exact coefficients, highest power first: 2*x^2 - 3*x + 1.
std::string polynomial_text(const algebra::RationalPolynomial& p, const std::string& var) {
    ExprPtr out;
    for (std::size_t i = p.coefficients().size(); i-- > 0;) {
        const BigRational& c = p.coefficients()[i];
        if (c.sign() == 0) continue;
        ExprPtr power = i == 0 ? nullptr : i == 1 ? b::var(var) : b::pow(b::var(var), b::num(static_cast<double>(i)));
        const BigRational size = c.sign() < 0 ? -c : c;
        ExprPtr t = !power ? rational(size) : size == BigRational(1) ? std::move(power) : b::mul(rational(size), std::move(power));
        if (!out) out = c.sign() < 0 ? b::neg(std::move(t)) : std::move(t);
        else out = c.sign() < 0 ? b::sub(std::move(out), std::move(t)) : b::add(std::move(out), std::move(t));
    }
    return out ? core::pretty(*out) : "0";
}

// n = k² d with d having no square factor below the trial bound: so sqrt(n) = k sqrt(d).
std::pair<BigInteger, BigInteger> square_part(BigInteger n) {
    BigInteger k(1);
    for (long long p = 2; p < 100000 && BigInteger(p * p) <= n; ++p) {
        const BigInteger square(p * p);
        while ((n % square).is_zero()) {
            n = n / square;
            k *= BigInteger(p);
        }
    }
    return {k, n};
}

Value exact_value(ExprPtr e, unsigned multiplicity) {
    Value v;
    v.exact = core::simplify(*e);
    v.numeric = core::evaluate_real(*v.exact);
    v.multiplicity = multiplicity;
    return v;
}

Value numeric_value(double x, unsigned multiplicity) {
    Value v;
    v.numeric = x + 0.0;   // -0 becomes 0
    v.multiplicity = multiplicity;
    return v;
}

SolutionSet one_variable(const std::string& var, std::vector<Value> values, std::string method) {
    std::sort(values.begin(), values.end(), [](const Value& a, const Value& c) { return a.numeric < c.numeric; });
    SolutionSet out;
    out.variables = {var};
    out.method = std::move(method);
    for (auto& v : values) {
        Point p;
        p.values[var] = std::move(v);
        out.points.push_back(std::move(p));
    }
    out.kind = out.points.empty() ? Kind::None : Kind::Finite;
    return out;
}

// ---- 1. linear systems: Gaussian elimination over ℚ ------------------------------------------------------

SolutionSet linear_system(const std::vector<ExprPtr>& fs, const std::vector<std::string>& vars,
                          const std::vector<algebra::LinearForm>& forms) {
    const std::size_t m = fs.size(), n = vars.size();
    // Rows a_1 x_1 + ... + a_n x_n = -c.
    std::vector<std::vector<BigRational>> rows(m, std::vector<BigRational>(n + 1));
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n; ++j) rows[i][j] = forms[i].coefficients[j];
        rows[i][n] = -forms[i].constant;
    }
    // Reduced row echelon form. Exact arithmetic, so any nonzero pivot is as good as another.
    std::vector<std::size_t> pivot_columns;
    std::size_t r = 0;
    for (std::size_t col = 0; col < n && r < m; ++col) {
        std::size_t pivot = r;
        while (pivot < m && rows[pivot][col].sign() == 0) ++pivot;
        if (pivot == m) continue;
        std::swap(rows[r], rows[pivot]);
        const BigRational lead = rows[r][col];
        for (auto& v : rows[r]) v = v / lead;
        for (std::size_t i = 0; i < m; ++i) {
            if (i == r || rows[i][col].sign() == 0) continue;
            const BigRational factor = rows[i][col];
            for (std::size_t j = 0; j <= n; ++j) rows[i][j] = rows[i][j] - factor * rows[r][j];
        }
        pivot_columns.push_back(col);
        ++r;
    }
    SolutionSet out;
    out.variables = vars;
    out.method = "exact: Gaussian elimination over Q (" + std::to_string(m) + " equation" + (m == 1 ? "" : "s") + ", rank " +
                 std::to_string(r) + ")";
    for (std::size_t i = r; i < m; ++i)
        if (rows[i][n].sign() != 0) {   // 0 = nonzero: inconsistent
            out.kind = Kind::None;
            return out;
        }
    if (r == n) {
        if (n == 0) {
            out.kind = Kind::All;
            return out;
        }
        Point p;
        for (std::size_t i = 0; i < r; ++i) p.values[vars[pivot_columns[i]]] = exact_value(rational(rows[i][n]), 1);
        out.points.push_back(std::move(p));
        out.kind = Kind::Finite;
        return out;
    }
    std::set<std::size_t> pivots(pivot_columns.begin(), pivot_columns.end());
    for (std::size_t j = 0; j < n; ++j)
        if (!pivots.count(j)) out.free.push_back(vars[j]);
    if (r == 0) {
        out.kind = Kind::All;
        return out;
    }
    for (std::size_t i = 0; i < r; ++i) {
        // x_pivot = rhs - Σ (coefficient · free variable)
        ExprPtr e = rational(rows[i][n]);
        for (std::size_t j = 0; j < n; ++j)
            if (!pivots.count(j) && rows[i][j].sign() != 0)
                e = b::sub(std::move(e), b::mul(rational(rows[i][j]), b::var(vars[j])));
        out.in_terms[vars[pivot_columns[i]]] = core::simplify(*e);
    }
    out.kind = Kind::Parametric;
    return out;
}

// ---- 2. a polynomial over ℚ: exact roots ------------------------------------------------------------

SolutionSet rational_polynomial(const algebra::RationalPolynomial& p, const std::string& var) {
    std::vector<Value> values;
    std::vector<std::string> notes;
    bool numeric = false;
    for (const auto& factor : algebra::factor_rational(p).factors) {
        const auto& c = factor.first.coefficients();   // integer coefficients, positive leading
        const unsigned m = factor.second;
        if (factor.first.degree() == 1) {   // a x + b
            values.push_back(exact_value(rational(-c[0] / c[1]), m));
        } else if (factor.first.degree() == 2) {   // a x² + b x + c: (-b ± sqrt(Δ)) / (2a)
            const BigInteger a = c[2].numerator(), bb = c[1].numerator(), cc = c[0].numerator();
            const BigInteger disc = bb * bb - BigInteger(4) * a * cc;
            if (disc.sign() < 0) {
                notes.push_back("the factor " + polynomial_text(factor.first, var) + " has only complex roots");
                continue;
            }
            const auto kd = square_part(disc);   // sqrt(Δ) = k sqrt(d); d isn't a square, or the factor would split
            const BigInteger g = gcd(gcd(bb, kd.first), BigInteger(2) * a);
            const BigInteger minus_b = -bb / g, k = kd.first / g, denominator = BigInteger(2) * a / g;
            for (int sign : {-1, 1}) {
                ExprPtr root_d = b::sqrt(natural(kd.second));
                ExprPtr surd = k == BigInteger(1) ? std::move(root_d) : b::mul(natural(k), std::move(root_d));
                ExprPtr numerator = minus_b.is_zero()
                                        ? (sign < 0 ? b::neg(std::move(surd)) : std::move(surd))
                                        : (sign < 0 ? b::sub(integer(minus_b), std::move(surd)) : b::add(integer(minus_b), std::move(surd)));
                ExprPtr root = denominator == BigInteger(1) ? std::move(numerator) : b::div(std::move(numerator), natural(denominator));
                values.push_back(exact_value(std::move(root), m));
            }
        } else {   // no root formula used: numerical roots of this factor, which has no repeated roots
            numeric = true;
            std::vector<double> d;
            for (const auto& k : c) d.push_back(k.to_double());
            const auto roots = algebra::real_roots(algebra::Polynomial<double>(d));
            for (double r : roots) values.push_back(numeric_value(r, m));
            notes.push_back("the irreducible factor " + polynomial_text(factor.first, var) +
                            " of degree " + std::to_string(factor.first.degree()) + " was solved numerically");
        }
    }
    SolutionSet out = one_variable(var, std::move(values), numeric ? "factored over Q; exact where degree <= 2"
                                                                    : "exact: factored over Q");
    out.notes = std::move(notes);
    return out;
}

// ---- 3. a polynomial with real coefficients -----------------------------------------------------------

SolutionSet real_polynomial(const algebra::Polynomial<double>& p, const std::string& var) {
    std::vector<Value> values;
    for (const auto& r : algebra::real_roots_with_multiplicity(p)) values.push_back(numeric_value(r.value, r.multiplicity));
    SolutionSet out = one_variable(var, std::move(values), "numerical: roots of a polynomial with real coefficients");
    out.notes.push_back("coefficients aren't rational, so the roots are computed numerically");
    return out;
}

// ---- 4. anything else in one variable --------------------------------------------------------------------

SolutionSet numerical(const core::Expression& f, const std::string& var, const SolveOptions& options) {
    std::vector<Value> values;
    for (double r : numerics::find_roots(f, var, options.search_min, options.search_max, options.samples))
        values.push_back(numeric_value(r, 1));
    SolutionSet out = one_variable(var, std::move(values),
                                   "numerical: sign changes in [" + utils::format_number(options.search_min) + ", " +
                                       utils::format_number(options.search_max) + "], refined by Brent's method");
    out.kind = Kind::Finite;   // an empty search proves nothing
    out.notes.push_back("roots outside the search interval, or where the function touches 0 without crossing, can be missed");
    return out;
}

// ---- 3. rational equations ---------------------------------------------------------------------------------

// Every divisor in f that depends on var: the denominators of the original equation, before anything cancels.
void divisors(const core::Expression& e, const std::string& var, std::vector<ExprPtr>& out) {
    if (auto* a = dynamic_cast<const core::Apply*>(&e)) {
        if (a->op().name() == "div" && core::contains_variable(*a->args()[1], var)) out.push_back(a->args()[1]->clone());
        if (a->op().name() == "pow" && core::contains_variable(*a->args()[0], var) && core::free_variables(*a->args()[1]).empty()) {
            bool negative = false;   // x^(-n) divides by x^n
            try {
                negative = core::evaluate_real(*a->args()[1]) < 0;
            } catch (const std::exception&) {
            }
            if (negative) out.push_back(a->args()[0]->clone());
        }
        for (const auto& arg : a->args()) divisors(*arg, var, out);
    }
}

// Whether a value makes one of the divisors 0, decided exactly when the value is.
bool at_pole(const Value& v, const std::string& var, const std::vector<ExprPtr>& ds) {
    for (const auto& d : ds) {
        if (v.is_exact()) {
            core::Substitution sub;
            sub.bind(var, *v.exact);
            const ExprPtr at = core::simplify(*sub.apply(*d));
            try {
                if (algebra::exact_value(*at).sign() == 0) return true;
                continue;
            } catch (const std::invalid_argument&) {   // a surd: decide numerically
            }
        }
        core::Environment<double> env;
        env.bind(var, v.numeric);
        try {
            if (std::fabs(core::evaluate_real(*d, env)) <= 1e-12) return true;
        } catch (const std::invalid_argument&) {
            return true;
        }
    }
    return false;
}

SolutionSet rational_equation(const algebra::RationalFunction& r, const std::string& var) {
    if (r.numerator.is_zero()) {   // f is 0 wherever it is defined
        SolutionSet out;
        out.variables = {var};
        out.kind = Kind::All;
        out.method = "exact: rational equation, denominators cleared";
        return out;
    }
    SolutionSet out = rational_polynomial(r.numerator, var);
    out.method = "exact: rational equation, denominators cleared" +
                 std::string(out.is_exact() ? "" : "; numeric for factors of degree 3 or more");
    return out;
}

// A one-variable answer minus the points where the equation, as written, divides by zero. simplify may have
// cancelled such a division (x/x is 1), so the divisors come from the original equations.
void drop_poles(SolutionSet& out, const std::vector<Equation>& equations, const std::string& var) {
    std::vector<ExprPtr> ds;
    for (const auto& e : equations) {
        divisors(*e.lhs, var, ds);
        divisors(*e.rhs, var, ds);
    }
    if (ds.empty()) return;
    if (out.kind == Kind::All) {
        out.notes.push_back("except where a denominator is 0");
        return;
    }
    std::vector<Point> kept;
    for (auto& p : out.points) {
        const Value& v = p.values.at(var);
        if (at_pole(v, var, ds))
            out.notes.push_back(var + (v.is_exact() ? " = " + core::pretty(*v.exact) : " ≈ " + utils::format_number(v.numeric)) +
                                " is left out: a denominator is 0 there");
        else kept.push_back(std::move(p));
    }
    const bool proven = out.kind == Kind::None || (out.kind == Kind::Finite && out.method.rfind("exact", 0) == 0) ||
                        out.method.find("factored") != std::string::npos;
    out.points = std::move(kept);
    if (out.points.empty() && proven) out.kind = Kind::None;
}

bool constant_zero(const core::Expression& f) {
    try {
        return algebra::exact_value(f).sign() == 0;
    } catch (const std::invalid_argument&) {
        return core::evaluate_real(f) == 0;
    }
}
} // namespace

namespace {
SolutionSet one_equation(const core::Expression& f, const std::string& var, const SolveOptions& options);
} // namespace

SolutionSet solve(const std::string& text, const SolveOptions& options) {
    return solve(parse_equations(text, {}, options.syntax), options);
}

SolutionSet solve(const std::vector<Equation>& equations, const SolveOptions& options) {
    std::vector<std::string> vars = options.variables;
    if (vars.empty()) {
        std::set<std::string> all;
        for (const auto& e : equations)
            for (const auto& v : e.variables()) all.insert(v);
        vars.assign(all.begin(), all.end());
    }
    std::vector<ExprPtr> fs;
    for (const auto& e : equations) {
        // Every symbol must be an unknown: a parameter such as `a` in `a*x = 1` would need answers with conditions.
        for (const auto& v : e.variables())
            if (std::find(vars.begin(), vars.end(), v) == vars.end())
                throw std::invalid_argument("'" + v + "' is not one of the unknowns; symbolic parameters are not supported yet");
        fs.push_back(e.difference());
    }

    // 1. Linear in the unknowns, with rational coefficients: exact, whatever the number of equations.
    std::vector<algebra::LinearForm> forms;
    try {
        for (const auto& f : fs) forms.push_back(algebra::linear_coefficients(*f, vars));
    } catch (const std::invalid_argument&) {
        forms.clear();
    }
    if (forms.size() == fs.size()) {
        SolutionSet out = linear_system(fs, vars, forms);
        if (vars.size() == 1) drop_poles(out, equations, vars[0]);
        return out;
    }

    if (vars.empty()) {   // no unknowns but irrational constants: true or false as numbers
        SolutionSet out;
        out.method = "no unknowns: compared numerically";
        out.kind = Kind::All;
        for (const auto& f : fs)
            if (!constant_zero(*f)) out.kind = Kind::None;
        return out;
    }
    if (fs.size() != 1 || vars.size() != 1) {
        std::string names;
        for (const auto& v : vars) names += (names.empty() ? "" : ", ") + v;
        throw std::invalid_argument(fs.size() == 1 ? "one nonlinear equation in several unknowns (" + names +
                                                         ") has infinitely many solutions; this isn't supported yet"
                                                   : "nonlinear systems (here in " + names + ") are not supported yet");
    }
    SolutionSet out = one_equation(*fs[0], vars[0], options);
    drop_poles(out, equations, vars[0]);
    return out;
}

namespace {
SolutionSet one_equation(const core::Expression& f, const std::string& var, const SolveOptions& options) {

    // 2. A polynomial with rational coefficients.
    try {
        const auto p = algebra::to_rational_polynomial(f, var);
        if (p.is_zero()) {
            SolutionSet out;
            out.variables = {var};
            out.kind = Kind::All;
            out.method = "exact: the equation holds identically";
            return out;
        }
        return rational_polynomial(p, var);
    } catch (const std::invalid_argument&) {
    }
    // 3. A rational equation with rational coefficients.
    try {
        return rational_equation(algebra::to_rational_function(f, var), var);
    } catch (const std::invalid_argument&) {
    }
    // 4. A polynomial with real coefficients.
    try {
        const auto p = algebra::from_expression(f, var);
        if (!p.is_zero()) return real_polynomial(p, var);
    } catch (const std::invalid_argument&) {
    }
    // 5. Anything else.
    return numerical(f, var, options);
}
} // namespace

} // namespace solve
} // namespace cppmath
