/**
 * @file solve.cpp
 * @brief The solver: classify the equations, then hand them to the module that can solve them.
 */
#include "cppmath/solve/solve.hpp"
#include "cppmath/solve/identities.hpp"
#include "cppmath/algebra/expression.hpp"
#include "cppmath/algebra/factor_rational.hpp"
#include "cppmath/algebra/roots.hpp"
#include "cppmath/number_theory/factorization.hpp"
#include "cppmath/core/Analysis.hpp"
#include "cppmath/core/Builders.hpp"
#include "cppmath/core/Constant.hpp"
#include "cppmath/core/Fold.hpp"
#include "cppmath/core/Match.hpp"
#include "cppmath/core/ValueInterpretation.hpp"
#include "cppmath/core/Variable.hpp"
#include "cppmath/core/parse/LatexParser.hpp"
#include "cppmath/core/Substitution.hpp"
#include "cppmath/core/Printer.hpp"
#include "cppmath/core/RealInterpretation.hpp"
#include "cppmath/core/Simplify.hpp"
#include "cppmath/core/Steps.hpp"
#include "cppmath/numerics/expression.hpp"
#include "cppmath/utils/format.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>

namespace cppmath {
namespace solve {

namespace {
using core::ExprPtr;
using number_theory::BigInteger;
using number_theory::BigRational;
namespace b = core::build;
using core::StepLog;

// ---- steps: LaTeX for the step log ---------------------------------------------------------------------------

std::string tex(const core::Expression& e) { return core::step_latex(e); }
std::string tex_eq(const core::Expression& l, const core::Expression& r) { return tex(*b::eq(l.clone(), r.clone())); }

// A polynomial = 0 reads best with a positive leading coefficient (both sides may be negated).
ExprPtr shown_polynomial(const algebra::RationalPolynomial& p, const std::string& var) {
    const bool negative = !p.is_zero() && p.leading().sign() < 0;
    return algebra::to_expression(negative ? p * algebra::RationalPolynomial({BigRational(-1)}) : p, var);
}
std::string tex_eq0(const core::Expression& f) { return tex_eq(f, *b::num(0)); }

bool is_one_literal(const core::Expression& e) {
    auto* c = dynamic_cast<const core::Constant*>(&e);
    return c && c->value() == 1;
}

std::string capitalized(std::string s) {
    if (!s.empty() && s[0] >= 'a' && s[0] <= 'z') s[0] = static_cast<char>(s[0] - 'a' + 'A');
    return s;
}

// "x = 1 \quad\text{or}\quad x = 2", or "x \approx 0.739" for numerical values.
std::string tex_values(const std::string& var, const std::vector<std::pair<ExprPtr, double>>& values) {
    std::string out;
    constexpr std::size_t most = 12;   // a search of sin x = cos x finds 64 roots: show the first few
    for (std::size_t i = 0; i < values.size(); ++i) {
        const auto& v = values[i];
        if (i == most) return out + " \\quad\\text{or}\\quad \\dots";
        if (!out.empty()) out += " \\quad\\text{or}\\quad ";
        out += v.first ? tex_eq(*b::var(var), *v.first) : var + " \\approx " + utils::format_number(v.second);
    }
    return out.empty() ? "\\text{no real solution}" : out;
}

// ---- exact numbers as expressions ------------------------------------------------------------------

ExprPtr rational(const BigRational& q) { return algebra::to_expression(q); }
ExprPtr integer(const BigInteger& n) { return algebra::to_expression(BigRational(n)); }
ExprPtr natural(const BigInteger& n) { return integer(n); }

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

// n = k² d with d square-free, from the prime factorisation of n > 0: so sqrt(n) = k sqrt(d).
std::pair<BigInteger, BigInteger> square_part(const BigInteger& n) { return number_theory::power_part(n, 2); }

// A step for sqrt(n) = k sqrt(d) when the root simplifies, showing the factorisation it comes from:
// sqrt(12) = sqrt(2^2 · 3) = 2 sqrt(3).
void root_step(StepLog* log, const BigInteger& n) {
    if (!log || n <= BigInteger(1)) return;
    const auto kd = square_part(n);
    if (kd.first == BigInteger(1)) return;   // no square factor: nothing to take out
    const std::string simplified = kd.second == BigInteger(1) ? kd.first.toString()
                                                               : kd.first.toString() + "\\sqrt{" + kd.second.toString() + "}";
    log->add("Simplify the root",
             "\\sqrt{" + n.toString() + "} = \\sqrt{" + number_theory::factorize(n).toLatex() + "} = " + simplified,
             "from the prime factorisation of $" + n.toString() + "$ (the fundamental theorem of arithmetic): each pair "
             "of equal primes comes out of the root");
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

// Row i as an equation: a_1 x_1 + ... + a_n x_n = rhs, for the steps.
ExprPtr row_equation(const std::vector<BigRational>& row, const std::vector<std::string>& vars) {
    ExprPtr lhs;
    for (std::size_t j = 0; j < vars.size(); ++j) {
        const BigRational& c = row[j];
        if (c.sign() == 0) continue;
        const BigRational size = c.sign() < 0 ? -c : c;
        ExprPtr term = size == BigRational(1) ? b::var(vars[j]) : b::mul(rational(size), b::var(vars[j]));
        if (!lhs) lhs = c.sign() < 0 ? b::neg(std::move(term)) : std::move(term);
        else lhs = c.sign() < 0 ? b::sub(std::move(lhs), std::move(term)) : b::add(std::move(lhs), std::move(term));
    }
    return b::eq(lhs ? std::move(lhs) : b::num(0), rational(row[vars.size()]));
}

std::string tex_system(const std::vector<std::vector<BigRational>>& rows, const std::vector<std::string>& vars) {
    std::string out = "\\begin{cases} ";
    for (std::size_t i = 0; i < rows.size(); ++i) out += (i ? " \\\\ " : "") + tex(*row_equation(rows[i], vars));
    return out + " \\end{cases}";
}

SolutionSet linear_system(const std::vector<ExprPtr>& fs, const std::vector<std::string>& vars,
                          const std::vector<algebra::LinearForm>& forms, StepLog* log = nullptr) {
    const std::size_t m = fs.size(), n = vars.size();
    // Rows a_1 x_1 + ... + a_n x_n = -c.
    std::vector<std::vector<BigRational>> rows(m, std::vector<BigRational>(n + 1));
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n; ++j) rows[i][j] = forms[i].coefficients[j];
        rows[i][n] = -forms[i].constant;
    }
    const bool single = m == 1 && n == 1;
    if (log) {
        if (single) log->add("Collect the terms", tex(*row_equation(rows[0], vars)));
        else log->add("Write the system", tex_system(rows, vars), "each equation with the unknowns on the left");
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
        if (log) {
            if (single) log->add("Divide both sides by $" + tex(*rational(lead)) + "$", tex(*row_equation(rows[0], vars)));
            else log->add("Eliminate $" + vars[col] + "$ from the other equations", tex_system(rows, vars),
                          "scale equation " + std::to_string(r) + " so the coefficient of $" + vars[col] +
                              "$ is 1, then subtract multiples of it from the others");
        }
    }
    SolutionSet out;
    out.variables = vars;
    out.method = "exact: Gaussian elimination over Q (" + std::to_string(m) + " equation" + (m == 1 ? "" : "s") + ", rank " +
                 std::to_string(r) + ")";
    for (std::size_t i = r; i < m; ++i)
        if (rows[i][n].sign() != 0) {   // 0 = nonzero: inconsistent
            if (log && !single)
                log->add("No solution", "0 = " + tex(*rational(rows[i][n])),
                         "a row of zeros on the left equals a nonzero number: the right-hand side is not in the column "
                         "space of the coefficients");
            out.kind = Kind::None;
            return out;
        }
    if (log && !single && r < n && n > 1)   // rank-nullity: the solutions are one point plus the null space
        log->add("Count the free unknowns", std::to_string(n) + " - " + std::to_string(r) + " = " + std::to_string(n - r),
                 "rank–nullity: the coefficient matrix has rank " + std::to_string(r) + ", so its null space has dimension "
                 "$n - r = " + std::to_string(n - r) + "$, and the solutions are one particular solution plus that null space");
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

// The factors Π g_i^(m_i) as an expression, for the steps (f = 0 is the same as this = 0).
ExprPtr factored_expression(const algebra::RationalFactorization& f, const std::string& var) {
    ExprPtr out;
    for (const auto& factor : f.factors) {
        ExprPtr g = algebra::to_expression(factor.first, var);
        if (factor.second > 1) g = b::pow(std::move(g), b::num(factor.second));
        out = out ? b::mul(std::move(out), std::move(g)) : std::move(g);
    }
    // The constant unit is left out: in an equation "= 0" a nonzero constant factor changes nothing.
    return out ? std::move(out) : rational(f.unit);
}

// p scaled to integer coefficients with no common factor and a positive leading coefficient.
algebra::RationalPolynomial primitive(const algebra::RationalPolynomial& p) {
    BigInteger denominators(1), common(0);
    for (const auto& k : p.coefficients()) denominators = denominators / gcd(denominators, k.denominator()) * k.denominator();
    std::vector<BigRational> c;
    for (const auto& k : p.coefficients()) {
        c.push_back(k * BigRational(denominators));
        common = gcd(common, c.back().numerator());
    }
    const BigRational scale(p.coefficients().back().sign() < 0 ? -common : common);
    for (auto& k : c) k = k / scale;
    return algebra::RationalPolynomial(std::move(c));
}

// k sqrt(d) / q as an expression, with k / q in lowest terms: 2 sqrt(3) / 4 is sqrt(3) / 2.
ExprPtr surd_over(const BigInteger& k, const BigInteger& d, const BigInteger& q) {
    if (d == BigInteger(1)) return rational(BigRational(k, q));
    const BigInteger g = gcd(k, q);
    const BigInteger top = k / g, bottom = q / g;
    ExprPtr root = b::sqrt(natural(d));
    ExprPtr num = top == BigInteger(1) ? std::move(root) : b::mul(natural(top), std::move(root));
    return bottom == BigInteger(1) ? std::move(num) : b::div(std::move(num), natural(bottom));
}

// re ± im i as LaTeX, for the steps.
std::string tex_complex(const core::Expression& re, const core::Expression& im, const char* sign) {
    const std::string i = is_one_literal(im) ? "i" : dynamic_cast<const core::Constant*>(&im) ? tex(im) + "i" : tex(im) + "\\,i";
    if (auto* c = dynamic_cast<const core::Constant*>(&re); c && c->value() == 0) return std::string(sign) + " " + i;
    return tex(re) + " " + sign + " " + i;
}

// The roots of a x² + b x + c (integers, a > 0) by the quadratic formula, each repeated m times, with the steps.
// Real roots go in `values`; when the discriminant is negative, the two complex conjugate roots go in `complex`.
void quadratic_formula(const BigInteger& a, const BigInteger& bb, const BigInteger& cc, const std::string& var, unsigned m,
                       std::vector<Value>& values, std::vector<ComplexValue>& complex, StepLog* log) {
    const BigInteger disc = bb * bb - BigInteger(4) * a * cc;
    const BigInteger two_a = BigInteger(2) * a;
    if (log) {
        log->add("Use the quadratic formula", var + " = \\frac{-b \\pm \\sqrt{b^{2} - 4ac}}{2a}",
                 "with $a = " + a.toString() + "$, $b = " + bb.toString() + "$, $c = " + cc.toString() + "$");
        log->add("Compute the discriminant", "\\Delta = b^{2} - 4ac = " + disc.toString(),
                 disc.sign() > 0   ? "it is positive, so there are two real roots"
                 : disc.sign() == 0 ? "it is zero, so there is one repeated real root"
                                    : "it is negative, so there are no real roots: the polynomial is irreducible over the reals, and its two roots are complex conjugates");
        const BigInteger minus_b = -bb;
        const std::string top = (minus_b.is_zero() ? "" : minus_b.toString() + " ") + "\\pm \\sqrt{" + disc.toString() + "}";
        log->add("Substitute into the formula", var + " = \\frac{" + top + "}{" + two_a.toString() + "}");
    }
    const std::size_t first = values.size();
    if (disc.sign() == 0) {
        values.push_back(exact_value(rational(BigRational(-bb, two_a)), 2 * m));
    } else if (disc.sign() > 0) {
        const auto kd = square_part(disc);   // sqrt(Δ) = k sqrt(d)
        root_step(log, disc);
        if (kd.second == BigInteger(1)) {     // a perfect square: rational roots
            for (int sign : {-1, 1})
                values.push_back(exact_value(rational(BigRational(-bb + (sign < 0 ? -kd.first : kd.first), two_a)), m));
        } else {
            const BigInteger g = gcd(gcd(bb, kd.first), two_a);
            const BigInteger minus_b = -bb / g, k = kd.first / g, denominator = two_a / g;
            for (int sign : {-1, 1}) {
                ExprPtr root_d = b::sqrt(natural(kd.second));
                ExprPtr surd = k == BigInteger(1) ? std::move(root_d) : b::mul(natural(k), std::move(root_d));
                ExprPtr numerator = minus_b.is_zero()
                                        ? (sign < 0 ? b::neg(std::move(surd)) : std::move(surd))
                                        : (sign < 0 ? b::sub(integer(minus_b), std::move(surd)) : b::add(integer(minus_b), std::move(surd)));
                ExprPtr root = denominator == BigInteger(1) ? std::move(numerator) : b::div(std::move(numerator), natural(denominator));
                values.push_back(exact_value(std::move(root), m));
            }
        }
    } else {   // (-b ± i sqrt(-Δ)) / (2a)
        const auto kd = square_part(-disc);
        root_step(log, -disc);
        const ExprPtr re = rational(BigRational(-bb, two_a));
        const ExprPtr im = surd_over(kd.first, kd.second, two_a);
        const double r = core::evaluate_real(*re), i = core::evaluate_real(*im);
        complex.push_back({ExprRef(re->clone()), ExprRef(im->clone()), {r, -i}, m});
        complex.push_back({ExprRef(re->clone()), ExprRef(im->clone()), {r, i}, m});
        if (log) log->add("Simplify", var + " = " + tex_complex(*re, *im, "\\pm"), "$i = \\sqrt{-1}$; these are not real");
        return;
    }
    if (log) {
        std::vector<std::pair<ExprPtr, double>> shown;
        for (std::size_t i = first; i < values.size(); ++i) shown.emplace_back(values[i].exact->clone(), 0);
        log->add("Simplify", tex_values(var, shown));
    }
}

// The non-real roots of an irreducible factor without a root formula, numerically.
void add_non_real(const algebra::RationalPolynomial& factor, unsigned m, std::vector<ComplexValue>& complex) {
    std::vector<double> d;
    for (const auto& k : factor.coefficients()) d.push_back(k.to_double());
    try {
        for (const auto& r : algebra::complex_roots(algebra::Polynomial<double>(d)))
            if (r.value.imag() != 0) complex.push_back({nullptr, nullptr, r.value, r.multiplicity * m});
    } catch (const std::invalid_argument&) {   // too wide a range for a double: leave them out
    }
}

// The fundamental theorem of algebra: a polynomial of degree n has n complex roots, counted with multiplicity. The
// non-real ones are kept in the answer (not as solutions, which are real), and a step accounts for all n.
void count_roots(SolutionSet& out, std::vector<ComplexValue> complex, std::size_t degree, StepLog* log) {
    if (complex.empty()) return;
    std::stable_sort(complex.begin(), complex.end(), [](const ComplexValue& a, const ComplexValue& c) {
        return a.numeric.real() != c.numeric.real() ? a.numeric.real() < c.numeric.real() : a.numeric.imag() < c.numeric.imag();
    });
    out.complex = std::move(complex);
    std::size_t real = 0, non_real = 0;
    for (const auto& p : out.points) real += p.values.begin()->second.multiplicity;
    for (const auto& c : out.complex) non_real += c.multiplicity;
    if (!log || degree < 3) return;   // a quadratic's two roots are already in its steps
    const auto count = [](std::size_t n, const char* what) { return std::to_string(n) + " " + what + (n == 1 ? " root" : " roots"); };
    log->add("Count the roots", out.complexToLatex(),
             "by the fundamental theorem of algebra, a polynomial of degree " + std::to_string(degree) + " has " +
                 std::to_string(degree) + " complex roots counted with multiplicity: here " + count(real, "real") + " and " +
                 count(non_real, "non-real") + ", which are these");
}

SolutionSet rational_polynomial(const algebra::RationalPolynomial& p, const std::string& var, StepLog* log = nullptr) {
    std::vector<Value> values;
    std::vector<ComplexValue> complex;
    std::vector<std::string> notes;
    bool numeric = false;
    // A quadratic goes straight to the formula, whether or not it factors; higher degrees are factored first, and so
    // are pure squares.
    algebra::RationalFactorization factorization;
    const bool formula = p.degree() == 2 && p.coefficients()[1].sign() != 0;   // x² = 2 is a pure power: take the root
    if (formula) factorization.factors.emplace_back(primitive(p), 1);
    else factorization = algebra::factor_rational(p);
    const bool several = factorization.factors.size() > 1 ||
                         (factorization.factors.size() == 1 && factorization.factors[0].second > 1);
    if (log && several) log->add("Factor", tex_eq0(*factored_expression(factorization, var)), "into factors irreducible over the rationals");
    for (const auto& factor : factorization.factors) {
        const auto& c = factor.first.coefficients();   // integer coefficients, positive leading
        const unsigned m = factor.second;
        const std::size_t first_value = values.size();
        // One group of steps per factor when there are several ("Solve x - 2 = 0").
        const ExprPtr g = algebra::to_expression(factor.first, var);
        StepLog::Group group(several ? log : nullptr, "Set a factor to zero", tex_eq0(*g),
                             several ? "a product is zero when one of its factors is" : "");
        if (factor.first.degree() == 1) {   // a x + b
            values.push_back(exact_value(rational(-c[0] / c[1]), m));
            if (log) log->add("Isolate $" + var + "$", tex_eq(*b::var(var), *values.back().exact));
        } else if (factor.first.degree() == 2) {   // a x² + b x + c: (-b ± sqrt(Δ)) / (2a)
            quadratic_formula(c[2].numerator(), c[1].numerator(), c[0].numerator(), var, m, values, complex, log);
        } else if (std::all_of(c.begin() + 1, c.end() - 1, [](const BigRational& k) { return k.sign() == 0; })) {
            // a x^n + c, a pure power: x^n = -c/a, so the real roots are ±|c/a|^(1/n)
            const BigRational q = -c.front() / c.back();
            const std::ptrdiff_t n = factor.first.degree();
            if (log) log->add("Isolate the power", tex_eq(*b::pow(b::var(var), b::num(static_cast<double>(n))), *rational(q)));
            add_non_real(factor.first, m, complex);
            if (q.sign() < 0 && n % 2 == 0) {
                if (log) log->add("No real root", "", "an even power is never negative");
                continue;
            }
            const ExprPtr root = b::pow(rational(q.sign() < 0 ? -q : q), b::div(b::num(1), b::num(static_cast<double>(n))));
            if (n % 2 == 0 || q.sign() < 0) values.push_back(exact_value(b::neg(root->clone()), m));
            if (n % 2 == 0 || q.sign() > 0) values.push_back(exact_value(root->clone(), m));
            if (log) {
                std::vector<std::pair<ExprPtr, double>> shown;
                for (std::size_t i = first_value; i < values.size(); ++i) shown.emplace_back(values[i].exact->clone(), 0);
                log->add("Take the root of both sides", tex_values(var, shown), n % 2 == 0 ? "both signs, since the power is even" : "");
            }
        } else {   // no root formula used: numerical roots of this factor, which has no repeated roots
            numeric = true;
            add_non_real(factor.first, m, complex);
            std::vector<double> d;
            for (const auto& k : c) d.push_back(k.to_double());
            const auto roots = algebra::real_roots(algebra::Polynomial<double>(d));
            for (double r : roots) values.push_back(numeric_value(r, m));
            if (log) {
                std::vector<std::pair<ExprPtr, double>> shown;
                for (double r : roots) shown.emplace_back(nullptr, r);
                log->add("Find the roots numerically", tex_values(var, shown),
                         "no root formula is used for an irreducible factor of degree " + std::to_string(factor.first.degree()));
            }
            notes.push_back("the irreducible factor " + polynomial_text(factor.first, var) +
                            " of degree " + std::to_string(factor.first.degree()) + " was solved numerically");
        }
    }
    SolutionSet out = one_variable(var, std::move(values), formula ? "exact: the quadratic formula"
                                                           : numeric ? "factored over Q; exact where degree <= 2"
                                                                     : "exact: factored over Q");
    out.notes = std::move(notes);
    count_roots(out, std::move(complex), static_cast<std::size_t>(p.degree()), log);
    return out;
}

// ---- 3. a polynomial with real coefficients -----------------------------------------------------------

SolutionSet real_polynomial(const algebra::Polynomial<double>& p, const std::string& var, StepLog* log = nullptr) {
    std::vector<Value> values;
    std::vector<std::pair<ExprPtr, double>> shown;
    for (const auto& r : algebra::real_roots_with_multiplicity(p)) {
        values.push_back(numeric_value(r.value, r.multiplicity));
        shown.emplace_back(nullptr, r.value);
    }
    if (log) log->add("Find the roots numerically", tex_values(var, shown), "the coefficients aren't rational");
    SolutionSet out = one_variable(var, std::move(values), "numerical: roots of a polynomial with real coefficients");
    out.notes.push_back("coefficients aren't rational, so the roots are computed numerically");
    return out;
}

// ---- 4. anything else in one variable --------------------------------------------------------------------

SolutionSet numerical(const core::Expression& f, const std::string& var, const SolveOptions& options, StepLog* log = nullptr) {
    std::vector<Value> values;
    std::vector<std::pair<ExprPtr, double>> shown;
    for (double r : numerics::find_roots(f, var, options.search_min, options.search_max, options.samples)) {
        values.push_back(numeric_value(r, 1));
        shown.emplace_back(nullptr, r);
    }
    if (log)
        log->add("Solve numerically", tex_values(var, shown),
                 "no exact method applies: look for sign changes of $" + tex(f) + "$ in $[" +
                     utils::format_number(options.search_min) + ", " + utils::format_number(options.search_max) +
                     "]$, and refine each by Brent's method");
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

SolutionSet rational_equation(const algebra::RationalFunction& r, const std::string& var, StepLog* log = nullptr) {
    if (log && r.denominator.degree() > 0) {
        log->add("Note the restriction", tex(*b::ne(algebra::to_expression(r.denominator, var), b::num(0))),
                 "a denominator can't be zero");
        log->add("Multiply both sides by the denominator", tex_eq0(*shown_polynomial(r.numerator, var)));
    }
    if (r.numerator.is_zero()) {   // f is 0 wherever it is defined
        SolutionSet out;
        out.variables = {var};
        out.kind = Kind::All;
        out.method = "exact: rational equation, denominators cleared";
        return out;
    }
    SolutionSet out = rational_polynomial(r.numerator, var, log);
    out.method = "exact: rational equation, denominators cleared" +
                 std::string(out.is_exact() ? "" : "; numeric for factors of degree 3 or more");
    return out;
}

// A one-variable answer minus the points where the equation, as written, divides by zero. simplify may have
// cancelled such a division (x/x is 1), so the divisors come from the original equations.
void drop_poles(SolutionSet& out, const std::vector<Equation>& equations, const std::string& var, StepLog* log = nullptr) {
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
        if (at_pole(v, var, ds) && log)
            log->add("Discard a value", v.is_exact() ? tex_eq(*b::var(var), *v.exact) : var + " \\approx " + utils::format_number(v.numeric),
                     "a denominator of the equation is zero there");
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

// ---- equations with one square root ------------------------------------------------------------------------------

// Every distinct sqrt(...) in e whose argument has the unknown.
void square_roots(const core::Expression& e, const std::string& var, std::vector<const core::Expression*>& out) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return;
    if (a->op().name() == "sqrt" && core::contains_variable(e, var) &&
        std::none_of(out.begin(), out.end(), [&](const core::Expression* seen) { return seen->equals(e); }))
        out.push_back(&e);
    for (const auto& k : a->args()) square_roots(*k, var, out);
}

ExprPtr replaced(const core::Expression& e, const core::Expression& target, const core::Expression& with) {
    if (e.equals(target)) return with.clone();
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return e.clone();
    std::vector<ExprPtr> args;
    for (const auto& k : a->args()) args.push_back(replaced(*k, target, with));
    return std::make_unique<core::Apply>(a->op(), std::move(args));
}

// f = 0 of the form A(x) + B(x) sqrt(g(x)) = 0 with rational polynomials: sqrt(x) = x - 2. Squaring B sqrt(g) = -A gives
// the polynomial equation A² - B² g = 0, whose roots are those of A ± B sqrt(g) = 0; the ones for the wrong sign are
// found by substituting, and dropped. Nothing is lost, so the answer is complete. nullopt for any other form.
std::optional<SolutionSet> radical_equation(const core::Expression& f, const std::string& var, StepLog* log) {
    std::vector<const core::Expression*> roots;
    square_roots(f, var, roots);
    if (roots.size() != 1) return std::nullopt;
    algebra::RationalPolynomial A, B, g;
    try {
        // f at sqrt(g) = t is A + B t exactly if its values at t = 0, 1 fit those at t = 2, 3, 5.
        auto at = [&](double t) { return algebra::to_rational_polynomial(*core::simplify(*replaced(f, *roots[0], *b::num(t))), var); };
        g = algebra::to_rational_polynomial(*static_cast<const core::Apply&>(*roots[0]).args()[0], var);
        A = at(0);
        B = at(1) - A;
        for (long long t : {2, 3, 5})
            if (!(at(static_cast<double>(t)) == A + B * algebra::RationalPolynomial({BigRational(t)}))) return std::nullopt;
    } catch (const std::invalid_argument&) {
        return std::nullopt;
    }
    if (B.is_zero()) return std::nullopt;
    const algebra::RationalPolynomial minus({BigRational(-1)});
    if (B.leading().sign() < 0) A = A * minus, B = B * minus;   // so the root stands with a positive coefficient
    const algebra::RationalPolynomial squared = A * A - B * B * g;
    const ExprPtr a = algebra::to_expression(A, var), coefficient = algebra::to_expression(B, var);
    const ExprPtr other = algebra::to_expression(A * minus, var);
    if (log) {
        log->add("Isolate the square root", tex_eq(*core::simplify(*b::mul(coefficient->clone(), roots[0]->clone())), *other));
        log->add("Square both sides", tex_eq(*algebra::to_expression(B * B * g, var), *algebra::to_expression(A * A, var)),
                 "this can add solutions, so each one is checked at the end");
    }
    if (squared.is_zero()) {   // |A| = B sqrt(g) everywhere: the solutions are where the signs agree
        if (B.degree() > 0) return std::nullopt;
        SolutionSet out;
        out.variables = {var};
        out.kind = Kind::Condition;
        out.condition = ExprRef(b::ge(other->clone(), b::num(0)));
        out.method = "exact: one square root, squared";
        if (log) log->add("Keep the sign", tex(*out.condition), "a square root is never negative");
        return out;
    }
    if (log) log->add("Move everything to one side", tex_eq0(*shown_polynomial(squared, var)));
    SolutionSet out = rational_polynomial(squared, var, log);
    std::vector<Point> kept;
    for (auto& p : out.points) {
        Value& v = p.values.at(var);
        core::Environment<double> env;
        env.bind(var, v.numeric);
        const double under = core::evaluate_real(*algebra::to_expression(g, var), env);
        const double left = core::evaluate_real(*coefficient, env) * std::sqrt(std::max(0.0, under)), right = core::evaluate_real(*other, env);
        const std::string shown = v.is_exact() ? tex_eq(*b::var(var), *v.exact) : var + " \\approx " + utils::format_number(v.numeric);
        const bool holds = under >= -1e-9 && std::fabs(left - right) <= 1e-7 * (1 + std::fabs(left) + std::fabs(right));
        if (log)
            log->add(holds ? "Check" : "Discard a value", shown,
                     holds ? "it satisfies the original equation" : "it comes from squaring, and doesn't satisfy the original equation");
        if (!holds) continue;
        v.multiplicity = 1;   // of the squared equation, not of this one
        kept.push_back(std::move(p));
    }
    out.points = std::move(kept);
    out.kind = out.points.empty() ? Kind::None : Kind::Finite;
    out.notes.clear();
    out.method = std::string(out.is_exact() ? "exact" : "partly numeric") + ": one square root, squared, and the solutions checked";
    return out;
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

// ---- identities: isolate the unknown, case by case --------------------------------------------------------------
//
// The driver matches the equation against the rule book (solve/identities.hpp), looks up which case holds for the
// parameters' values (one case when they are numbers, every case allowed by the assumptions when they are symbols),
// and solves each resulting equation for the unknown again, until the unknown stands alone.

// An identity's case said it doesn't handle the equation, or none applied where one was needed.
struct NotHandled : std::invalid_argument {
    using std::invalid_argument::invalid_argument;
};

struct Context {
    std::string var;                       // the unknown
    const SolveOptions* options = nullptr;
    std::vector<ExprPtr> assumptions;      // Bool conditions on the parameters
    std::set<std::string> taken;           // names in use, so a new integer k doesn't collide
    std::set<std::string> integer_names;   // the integers introduced so far
    std::vector<std::string> rules;        // identities used, in order, for `method`
    int depth = 0;
    StepLog* log = nullptr;                // where the steps go, if anywhere
};

SolutionSet one_equation(const core::Expression& lhs, const core::Expression& rhs, Context& ctx);
std::optional<SolutionSet> by_identities(const core::Expression& lhs, const core::Expression& rhs, Context& ctx);

SolutionSet with_kind(Kind kind, const std::string& var) {
    SolutionSet out;
    out.variables = {var};
    out.kind = kind;
    return out;
}

bool is_zero_literal(const core::Expression& e) {
    auto* c = dynamic_cast<const core::Constant*>(&e);
    return c && c->value() == 0;
}

// A fraction in front reads better on top: (5/6) * pi as 5 * pi / 6, (1/2) * log(5) as log(5) / 2.
ExprPtr tidy(const core::Expression& e) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return e.clone();
    std::vector<ExprPtr> args;
    for (const auto& k : a->args()) args.push_back(tidy(*k));
    if (a->op().name() == "mul") {
        const core::Expression* front = args[0].get();
        bool negative = false;
        if (auto* n = dynamic_cast<const core::Apply*>(front); n && n->op().name() == "neg") {
            front = n->args()[0].get();
            negative = true;
        }
        auto* frac = dynamic_cast<const core::Apply*>(front);
        if (frac && frac->op().name() == "div" && dynamic_cast<const core::Constant*>(frac->args()[0].get()) &&
            dynamic_cast<const core::Constant*>(frac->args()[1].get())) {
            const double p = static_cast<const core::Constant&>(*frac->args()[0]).value();
            ExprPtr top = p == 1 ? std::move(args[1]) : b::mul(b::num(p), std::move(args[1]));
            ExprPtr out = b::div(std::move(top), frac->args()[1]->clone());
            return negative ? b::neg(std::move(out)) : std::move(out);
        }
    }
    return std::make_unique<core::Apply>(a->op(), std::move(args));
}

// The shorter of two tidy forms of a constant: simplify's, or with like terms gathered (pi - pi/6 is 5 * pi / 6).
ExprPtr neat(const core::Expression& e) {
    ExprPtr plain = core::simplify(e);
    ExprPtr gathered = tidy(*core::combine_like_terms(e));
    return core::node_count(*gathered) <= core::node_count(*plain) ? std::move(gathered) : std::move(plain);
}

// k times a coefficient, as written by hand: 2k * pi, k * pi / 2, k * pi.
ExprPtr times_integer(ExprPtr c, const std::string& k) {
    if (auto* a = dynamic_cast<const core::Apply*>(c.get())) {
        if (a->op().name() == "div") return b::div(times_integer(a->args()[0]->clone(), k), a->args()[1]->clone());
        if (a->op().name() == "neg") return b::neg(times_integer(a->args()[0]->clone(), k));
        if (a->op().name() == "mul" && dynamic_cast<const core::Constant*>(a->args()[0].get()))
            return b::mul(b::mul(a->args()[0]->clone(), b::var(k)), a->args()[1]->clone());
    }
    if (auto* n = dynamic_cast<const core::Constant*>(c.get())) {
        if (n->value() == 1) return b::var(k);
        return b::mul(c->clone(), b::var(k));
    }
    return b::mul(b::var(k), std::move(c));
}

// A family member written as c0 + c1 k (+ c2 m ...): the solutions are linear in their integers, so the
// coefficients come from substituting 0 and 1, and the form is checked numerically at k = 2.
ExprPtr family_form(const core::Expression& e, const std::vector<std::string>& integers) {
    auto at = [&](const std::string& one) {
        core::Substitution s;
        for (const auto& k : integers) s.bind(k, core::Constant(k == one ? 1.0 : 0.0));
        return s.apply(e);
    };
    ExprPtr c0 = neat(*at(""));
    ExprPtr out = is_zero_literal(*c0) ? nullptr : c0->clone();
    for (const auto& k : integers) {
        ExprPtr ck = neat(*b::sub(at(k), at("")));
        if (is_zero_literal(*ck)) continue;
        ExprPtr term = times_integer(std::move(ck), k);
        out = out ? b::add(std::move(out), std::move(term)) : std::move(term);
    }
    if (!out) out = b::num(0);
    try {   // linear in the integers? compare at 2 (only possible when nothing else is free)
        core::Environment<double> env;
        for (const auto& k : integers) env.bind(k, 2.0);
        if (std::fabs(core::evaluate_real(e, env) - core::evaluate_real(*out, env)) > 1e-9) return core::simplify(e);
    } catch (const std::exception&) {
    }
    return out;
}

// The value of a solution `var = e`. Its numeric value is at k = 0 for a family, NaN if it depends on parameters.
Value value_of(const core::Expression& e, const Context& ctx) {
    Value v;
    std::vector<std::string> integers;
    for (const auto& name : core::free_variables(e))
        if (ctx.integer_names.count(name)) integers.push_back(name);
    v.exact = integers.empty() ? neat(e) : family_form(e, integers);
    core::Environment<double> env;
    bool parametric = false;
    for (const auto& name : core::free_variables(*v.exact)) {
        if (ctx.integer_names.count(name)) env.bind(name, 0.0);
        else parametric = true;
    }
    v.numeric = std::numeric_limits<double>::quiet_NaN();
    if (!parametric) {
        try {
            v.numeric = core::evaluate_real(*v.exact, env) + 0.0;
        } catch (const std::exception&) {
        }
    }
    return v;
}

bool same_value(const Value& a, const Value& c) {
    if (a.is_exact() && c.is_exact() && a.exact->equals(*c.exact)) return true;
    return std::isfinite(a.numeric) && std::isfinite(c.numeric) && std::fabs(a.numeric - c.numeric) <= 1e-9 &&
           (!a.is_exact() || !c.is_exact() || core::free_variables(*a.exact).empty() == core::free_variables(*c.exact).empty());
}

// The solutions of a one-variable answer as a Bool expression: var = v1 or var = v2 ...
ExprPtr as_condition(const SolutionSet& s, const std::string& var) {
    if (s.kind == Kind::Condition) return s.condition->clone();
    ExprPtr out;
    for (const auto& p : s.points) {
        const Value& v = p.values.at(var);
        ExprPtr eq = b::eq(b::var(var), v.is_exact() ? v.exact->clone() : b::num(v.numeric));
        out = out ? b::logical_or(std::move(out), std::move(eq)) : std::move(eq);
    }
    return out ? std::move(out) : b::boolean(false);
}

SolutionSet unite_solutions(const SolutionSet& a, const SolutionSet& c, const std::string& var);

// Either answer: the union of two one-variable solution sets, with the non-real roots of both (u³ = 1/3 or u³ = 1/2).
SolutionSet unite(const SolutionSet& a, const SolutionSet& c, const std::string& var) {
    SolutionSet out = unite_solutions(a, c, var);
    std::vector<ComplexValue> complex = a.complex;
    for (const auto& z : c.complex) {
        bool seen = false;
        for (const auto& w : complex) seen = seen || std::abs(z.numeric - w.numeric) <= 1e-9 * (1 + std::abs(w.numeric));
        if (!seen) complex.push_back(z);
    }
    std::stable_sort(complex.begin(), complex.end(), [](const ComplexValue& p, const ComplexValue& q) {
        return p.numeric.real() != q.numeric.real() ? p.numeric.real() < q.numeric.real() : p.numeric.imag() < q.numeric.imag();
    });
    out.complex = std::move(complex);
    return out;
}

SolutionSet unite_solutions(const SolutionSet& a, const SolutionSet& c, const std::string& var) {
    if (a.kind == Kind::None) return c;
    if (c.kind == Kind::None) return a;
    if (a.kind == Kind::Cases || c.kind == Kind::Cases) {   // distribute over the cases of one side
        const SolutionSet& cased = a.kind == Kind::Cases ? a : c;
        const SolutionSet& other = a.kind == Kind::Cases ? c : a;
        SolutionSet out = cased;
        for (auto& br : out.cases) br.answer = std::make_shared<SolutionSet>(unite(*br.answer, other, var));
        return out;
    }
    if (a.kind == Kind::All) return a;
    if (c.kind == Kind::All) return c;
    if (a.kind == Kind::Condition || c.kind == Kind::Condition) {
        SolutionSet out = with_kind(Kind::Condition, var);
        out.condition = core::simplify(*b::logical_or(as_condition(a, var), as_condition(c, var)));
        return out;
    }
    SolutionSet out = a;   // both Finite
    for (const auto& p : c.points) {
        bool seen = false;
        for (const auto& q : out.points) seen = seen || same_value(p.values.at(var), q.values.at(var));
        if (!seen) out.points.push_back(p);
    }
    for (const auto& n : c.integers)
        if (std::find(out.integers.begin(), out.integers.end(), n) == out.integers.end()) out.integers.push_back(n);
    for (const auto& n : c.notes)
        if (std::find(out.notes.begin(), out.notes.end(), n) == out.notes.end()) out.notes.push_back(n);
    const bool comparable = std::all_of(out.points.begin(), out.points.end(),
                                        [&](const Point& p) { return std::isfinite(p.values.at(var).numeric); });
    if (comparable)
        std::stable_sort(out.points.begin(), out.points.end(), [&](const Point& p, const Point& q) {
            return p.values.at(var).numeric < q.values.at(var).numeric;
        });
    return out;
}

// Whether a Bool condition holds with var = value; nullopt if it can't be decided (parameters, or undefined).
std::optional<bool> decide(const core::Expression& condition, const std::string& var, const Value& value) {
    if (!value.is_exact() || !core::free_variables(*value.exact).empty()) return std::nullopt;
    core::Substitution sub;
    sub.bind(var, *value.exact);
    const ExprPtr at = sub.apply(condition);
    if (!core::free_variables(*at).empty()) return std::nullopt;   // it depends on parameters
    try {
        return core::evaluate_value(*at).as_bool();
    } catch (const std::exception&) {
        return false;   // undefined there, so not a solution
    }
}

// How a constant compares with an integer breakpoint: exactly when it is rational, otherwise as a double.
std::function<int(long long)> comparator(const core::Expression& e) {
    try {
        const BigRational q = algebra::exact_value(e);
        return [q](long long bp) { return (q - BigRational(bp)).sign(); };
    } catch (const std::invalid_argument&) {
    }
    const double d = core::evaluate_real(e);
    return [d](long long bp) {
        const double x = static_cast<double>(bp);
        if (std::fabs(d - x) <= 1e-12 * (1 + std::fabs(x))) return 0;
        return d < x ? -1 : 1;
    };
}

// The cells an axis's parameter can be in: one if its value is a known number, otherwise those the assumptions allow.
std::vector<std::size_t> possible_cells(const Axis& axis, const core::Expression& value, const Context& ctx) {
    if (core::free_variables(value).empty()) {
        try {
            if (axis.type == Axis::Type::Parity)
                return {axis.locate_parity(static_cast<long long>(core::evaluate_real(value)))};
            return {axis.locate(comparator(value))};
        } catch (const std::exception&) {   // can't be evaluated: treat it as unknown
        }
    }
    std::vector<std::size_t> out;
    auto* named = dynamic_cast<const core::Variable*>(&value);
    for (std::size_t cell = 0; cell < axis.cells(); ++cell) {
        bool allowed = true;
        if (named) {   // assumptions about this parameter alone decide whether some of the cell is allowed
            allowed = false;
            for (double s : axis.samples(cell)) {
                bool ok = true;
                for (const auto& a : ctx.assumptions) {
                    const auto vars = core::free_variables(*a);
                    if (vars.size() != 1 || !vars.count(named->name())) continue;
                    core::Environment<core::Value> env;
                    env.bind(named->name(), core::Value::real(s));
                    try {
                        ok = ok && core::evaluate_value(*a, env).as_bool();
                    } catch (const std::exception&) {
                        ok = false;
                    }
                }
                allowed = allowed || ok;
            }
        }
        if (allowed) out.push_back(cell);
    }
    return out;
}

// A fresh name for the integer of a periodic family: k, m, k₁, k₂, ...
std::string fresh_integer(Context& ctx) {
    static const char* const subscripts[] = {"₁", "₂", "₃", "₄", "₅", "₆", "₇", "₈", "₉"};
    std::vector<std::string> names = {"k", "m"};
    for (const char* s : subscripts) names.push_back(std::string("k") + s);
    for (const auto& n : names)
        if (!ctx.taken.count(n)) {
            ctx.taken.insert(n);
            ctx.integer_names.insert(n);
            return n;
        }
    throw NotHandled("too many periodic families");
}

void split_or(const core::Expression& e, std::vector<const core::Expression*>& out) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (a && a->op().name() == "or") {
        for (const auto& k : a->args()) split_or(*k, out);
        return;
    }
    out.push_back(&e);
}

SolutionSet solve_for(const core::Expression& lhs, const core::Expression& rhs, Context& ctx);

// What case `i` of an identity concludes, with its pattern variables bound.
SolutionSet conclude(const Identity& id, std::size_t i, const core::Bindings& bound, Context& ctx) {
    const Outcome& outcome = id.source().cases[i].outcome;
    const std::string title = capitalized(id.source().name), why = id.source().explanation;
    if (ctx.log) {
        if (outcome.kind == Outcome::Kind::None) ctx.log->add(title, "\\text{no solution}", why);
        if (outcome.kind == Outcome::Kind::All) ctx.log->add(title, "\\text{every } " + ctx.var, why);
        if (outcome.kind == Outcome::Kind::Where)
            ctx.log->add(title, tex(*core::simplify(*core::instantiate(*id.outcome(i), bound))), why);
    }
    switch (outcome.kind) {
        case Outcome::Kind::None: return with_kind(Kind::None, ctx.var);
        case Outcome::Kind::Unhandled: throw NotHandled(outcome.text);
        case Outcome::Kind::All:
            if (!id.requirement(i)) return with_kind(Kind::All, ctx.var);
            {
                SolutionSet out = with_kind(Kind::Condition, ctx.var);
                out.condition = core::simplify(*core::instantiate(*id.requirement(i), bound));
                return out;
            }
        case Outcome::Kind::Where: {
            SolutionSet out = with_kind(Kind::Condition, ctx.var);
            out.condition = core::simplify(*core::instantiate(*id.outcome(i), bound));
            return out;
        }
        case Outcome::Kind::Solve: break;
    }
    // Equations u = ..., alternatives joined by "or". A k in them is a new integer, renamed if k is taken.
    ExprPtr text = core::instantiate(*id.outcome(i), bound);
    std::string integer;
    if (core::contains_variable(*id.outcome(i), "k")) {
        integer = fresh_integer(ctx);
        core::Substitution rename;
        rename.bind("k", core::Variable(integer));
        text = rename.apply(*text);
    }
    std::vector<const core::Expression*> alternatives;
    split_or(*text, alternatives);
    if (ctx.log) {   // the equations the identity leads to, each tidied ("x - 3 = 5 - 3" reads as x - 3 = 2)
        std::string shown;
        for (const auto* alt : alternatives) {
            auto* eq = dynamic_cast<const core::Apply*>(alt);
            const std::string one = eq && eq->args().size() == 2
                                        ? tex_eq(*tidy(*eq->args()[0]), *tidy(*eq->args()[1]))
                                        : tex(*alt);
            shown += (shown.empty() ? "" : " \\quad\\text{or}\\quad ") + one;
        }
        std::string detail = why;
        if (!integer.empty()) detail += (detail.empty() ? "" : "; ") + ("$" + integer + "$ is any integer");
        ctx.log->add(title, shown, detail);
    }
    SolutionSet out = with_kind(Kind::None, ctx.var);
    for (const auto* alt : alternatives) {
        auto* eq = dynamic_cast<const core::Apply*>(alt);
        if (!eq || eq->args().size() != 2) throw std::logic_error("identity '" + id.source().name + "': not an equation");
        // Several alternatives are solved one by one, each under its own heading.
        StepLog::Group group(alternatives.size() > 1 ? ctx.log : nullptr, "Solve",
                             tex_eq(*tidy(*eq->args()[0]), *tidy(*eq->args()[1])));
        out = unite(out, solve_for(*eq->args()[0], *eq->args()[1], ctx), ctx.var);
    }
    if (!integer.empty() && (out.kind == Kind::Finite || out.kind == Kind::Cases) &&
        std::find(out.integers.begin(), out.integers.end(), integer) == out.integers.end())
        out.integers.push_back(integer);
    if (id.requirement(i) && out.kind == Kind::All) {   // |x| = x: x = x always holds, so all that is left is x >= 0
        out = with_kind(Kind::Condition, ctx.var);
        out.condition = core::simplify(*core::instantiate(*id.requirement(i), bound));
        if (ctx.log) ctx.log->add("Keep the condition", tex(*out.condition));
        return out;
    }
    if (id.requirement(i) && out.kind == Kind::Finite) {
        const ExprPtr require = core::instantiate(*id.requirement(i), bound);
        std::vector<Point> kept;
        for (auto& p : out.points) {
            const auto ok = decide(*require, ctx.var, p.values.at(ctx.var));
            if (ok == false) {
                const Value& v = p.values.at(ctx.var);
                if (ctx.log && v.is_exact())
                    ctx.log->add("Discard a value", tex_eq(*b::var(ctx.var), *v.exact), "it doesn't meet $" + tex(*require) + "$");
                continue;
            }
            if (!ok) out.notes.push_back("provided " + core::pretty(*require));
            kept.push_back(std::move(p));
        }
        out.points = std::move(kept);
        if (out.points.empty()) out.kind = Kind::None;
    }
    return out;
}

// Apply a matched identity: the case its table gives, or every possible case with its condition.
SolutionSet apply_identity(const Identity& id, const core::Bindings& bound, Context& ctx) {
    ctx.rules.push_back(id.source().name);
    const auto& axes = id.source().axes;
    std::vector<std::vector<std::size_t>> options;
    for (const auto& axis : axes) options.push_back(possible_cells(axis, *bound.at(axis.parameter), ctx));

    // Every combination of possible cells, looked up in the table.
    std::set<std::size_t> cases;
    std::vector<std::size_t> pick(axes.size(), 0);
    while (true) {
        std::vector<std::size_t> coords(axes.size());
        for (std::size_t i = 0; i < axes.size(); ++i) coords[i] = options[i][pick[i]];
        cases.insert(id.case_at(id.cell(coords)));
        std::size_t i = 0;
        while (i < axes.size() && ++pick[i] == options[i].size()) pick[i++] = 0;
        if (i == axes.size()) break;
    }

    if (cases.size() == 1) return conclude(id, *cases.begin(), bound, ctx);
    SolutionSet out = with_kind(Kind::Cases, ctx.var);
    for (std::size_t i : cases) {
        ExprPtr condition = core::simplify(*core::instantiate(*id.condition(i), bound));
        StepLog::Group group(ctx.log, "Case", tex(*condition), "the answer depends on the parameters");
        SolutionSet answer;
        const std::set<std::string> taken = ctx.taken;   // branches are separate, so each may call its integer k
        try {
            answer = conclude(id, i, bound, ctx);
        } catch (const NotHandled& e) {   // one case not handled: say so, and keep the others
            answer = with_kind(Kind::Finite, ctx.var);
            answer.notes.push_back(e.what());
            out.notes.push_back("not solved when " + core::pretty(*condition) + ": " + e.what());
        }
        ctx.taken = taken;
        if (answer.kind == Kind::Cases) {   // nested cases: both conditions must hold
            for (const auto& br : answer.cases)
                out.cases.push_back({ExprRef(core::simplify(*b::logical_and(condition->clone(), br.condition->clone()))),
                                     br.answer});
        } else {
            out.cases.push_back({ExprRef(std::move(condition)), std::make_shared<SolutionSet>(std::move(answer))});
        }
    }
    return out;
}

std::optional<SolutionSet> try_rules(const core::Expression& lhs, const core::Expression& rhs, Context& ctx) {
    for (const Identity* id : identities().candidates(lhs))
        if (auto bound = id->match(lhs, rhs, ctx.var)) return apply_identity(*id, *bound, ctx);
    return std::nullopt;
}

// ---- the quadratic formula, in the unknown or in part of it -----------------------------------------------------
//
// a g² + b g + c = 0, with a, b, c free of the unknown and a ≠ 0, where g is the unknown, a power of it (u³), or a
// function of it (e^x, sin x, 2^x). Solve for g by the formula, with cases on a and on the discriminant when they
// are symbolic, then solve g = each root.

struct Quadratic {
    ExprPtr inner;     // g
    std::string name;  // what stands for g in the steps: the unknown itself, or a new letter
    ExprPtr a, b, c;   // the coefficients
};

const core::Apply* as_apply(const core::Expression& e, const char* op) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    return a && a->op().name() == op ? a : nullptr;
}

// A positive integer literal's value, or 0.
long long positive_integer(const core::Expression& e) {
    auto* c = dynamic_cast<const core::Constant*>(&e);
    if (!c || c->value() < 1 || c->value() > 1000 || c->value() != std::floor(c->value())) return 0;
    return static_cast<long long>(c->value());
}

// exp(n u) as exp(u)^n and a^(n u) as (a^u)^n for integers n ≥ 2, so that e^{2x} shows itself as (e^x)².
ExprPtr split_powers(const core::Expression& e, const std::string& var) {
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a || !core::contains_variable(e, var)) return e.clone();
    std::vector<ExprPtr> args;
    for (const auto& k : a->args()) args.push_back(split_powers(*k, var));
    // 4^u as (2^u)^2: an integer base that is a perfect power, so that 4^x - 3 * 2^x + 2 is a quadratic in 2^x.
    if (a->op().name() == "pow" && core::contains_variable(*args[1], var))
        if (const long long base = positive_integer(*args[0]); base >= 4) {
            for (long long root = 2; root * root <= base; ++root) {
                long long power = root, n = 1;
                while (power < base) {
                    power *= root;
                    ++n;
                }
                if (power == base)
                    return b::pow(split_powers(*b::pow(b::num(static_cast<double>(root)), args[1]->clone()), var),
                                  b::num(static_cast<double>(n)));
            }
        }
    const core::Expression& exponent = a->op().name() == "exp" ? *args[0] : a->op().name() == "pow" ? *args[1] : e;
    if (&exponent != &e && core::contains_variable(exponent, var) &&
        (a->op().name() == "exp" || !core::contains_variable(*args[0], var))) {
        if (auto* m = as_apply(exponent, "mul"); m && m->args().size() == 2) {
            for (int side = 0; side < 2; ++side) {
                const long long n = positive_integer(*m->args()[side]);
                if (n < 2) continue;
                ExprPtr rest = m->args()[1 - side]->clone();
                ExprPtr base = a->op().name() == "exp" ? b::exp(std::move(rest)) : b::pow(args[0]->clone(), std::move(rest));
                return b::pow(std::move(base), b::num(static_cast<double>(n)));
            }
        }
    }
    return std::make_unique<core::Apply>(a->op(), std::move(args));
}

void add_candidate(const core::Expression& e, std::vector<ExprPtr>& out) {
    for (const auto& c : out)
        if (c->equals(e)) return;
    out.push_back(e.clone());
}

// What the equation might be quadratic in: the functions of the unknown it contains (sin x, e^x, 2^x, ln x).
void function_candidates(const core::Expression& e, const std::string& var, std::vector<ExprPtr>& out) {
    if (!core::contains_variable(e, var)) return;
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return;
    const std::string& op = a->op().name();
    if (op == "add" || op == "sub" || op == "mul" || op == "div" || op == "neg") {
        for (const auto& k : a->args()) function_candidates(*k, var, out);
        return;
    }
    if (op == "pow" && !core::contains_variable(*a->args()[1], var)) {
        function_candidates(*a->args()[0], var, out);
        return;
    }
    // Square roots are left to the radical method (isolate and square), which writes x = (3 + sqrt(5)) / 2 where the
    // substitution t = sqrt(x) would give ((1 + sqrt(5)) / 2)^2.
    if (op == "sqrt") return;
    add_candidate(e, out);
}

// The gcd of the exponents of the unknown: 3 in u^6 - 3 u^3 + 2, so that it is a quadratic in u^3.
long long exponent_gcd(const core::Expression& e, const std::string& var) {
    if (auto* v = dynamic_cast<const core::Variable*>(&e)) return v->name() == var ? 1 : 0;
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return 0;
    if (a->op().name() == "pow") {
        auto* v = dynamic_cast<const core::Variable*>(a->args()[0].get());
        const long long n = positive_integer(*a->args()[1]);
        if (v && v->name() == var && n > 0) return n;
    }
    long long g = 0;
    for (const auto& k : a->args()) {
        const long long h = exponent_gcd(*k, var);
        g = std::gcd(g, h);
    }
    return g;
}

// e with g replaced by the variable t, and u^(n k) by t^n when g = u^k.
ExprPtr in_terms_of(const core::Expression& e, const core::Expression& g, const std::string& t) {
    if (e.equals(g)) return b::var(t);
    const core::Apply* power = as_apply(g, "pow");
    const long long k = power && dynamic_cast<const core::Variable*>(power->args()[0].get()) ? positive_integer(*power->args()[1]) : 0;
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return e.clone();
    if (k > 1 && a->op().name() == "pow" && a->args()[0]->equals(*power->args()[0])) {
        const long long n = positive_integer(*a->args()[1]);
        if (n > 0 && n % k == 0) return n == k ? b::var(t) : b::pow(b::var(t), b::num(static_cast<double>(n / k)));
    }
    std::vector<ExprPtr> args;
    for (const auto& c : a->args()) args.push_back(in_terms_of(*c, g, t));
    return std::make_unique<core::Apply>(a->op(), std::move(args));
}

// f as a g² + b g + c with b ≠ 0, for the first g that works. (With b = 0 it is a pure square, u² = c, which the
// identities solve more neatly.)
std::optional<Quadratic> find_quadratic(const core::Expression& f_in, const Context& ctx) {
    const std::string& var = ctx.var;
    const ExprPtr f = split_powers(f_in, var);
    std::string name;
    for (const char* n : {"t", "u", "w", "s", "z"})
        if (n != var && !ctx.taken.count(n)) {
            name = n;
            break;
        }
    std::vector<ExprPtr> candidates;
    const long long k = exponent_gcd(*f, var);
    if (k > 1) candidates.push_back(b::pow(b::var(var), b::num(static_cast<double>(k))));
    candidates.push_back(b::var(var));
    function_candidates(*f, var, candidates);
    for (const auto& g : candidates) {
        const bool plain = g->equals(core::Variable(var));
        if (!plain && name.empty()) continue;
        const std::string t = plain ? var : name;
        const ExprPtr in_t = plain ? f->clone() : in_terms_of(*f, *g, t);
        if (!plain && core::contains_variable(*in_t, var)) continue;
        std::vector<ExprPtr> c;
        try {
            c = algebra::polynomial_coefficients(*in_t, t);
        } catch (const std::invalid_argument&) {
            continue;
        }
        if (c.size() != 3 || is_zero_literal(*c[1])) continue;
        return Quadratic{g->clone(), t, std::move(c[2]), std::move(c[1]), std::move(c[0])};
    }
    return std::nullopt;
}

// a t² + b t + c, for the steps.
ExprPtr quadratic_expression(const Quadratic& q) {
    return core::simplify(*b::add(b::add(b::mul(q.a->clone(), b::pow(b::var(q.name), b::num(2))), b::mul(q.b->clone(), b::var(q.name))),
                                  q.c->clone()));
}

// One case of an answer: nested cases get both conditions.
void add_case(SolutionSet& out, ExprPtr condition, SolutionSet answer) {
    if (answer.kind == Kind::Cases) {
        for (const auto& br : answer.cases)
            out.cases.push_back({ExprRef(core::simplify(*b::logical_and(condition->clone(), br.condition->clone()))), br.answer});
        return;
    }
    out.cases.push_back({ExprRef(std::move(condition)), std::make_shared<SolutionSet>(std::move(answer))});
}

std::optional<SolutionSet> by_quadratic(const core::Expression& lhs, const core::Expression& rhs, Context& ctx) {
    const std::string& var = ctx.var;
    std::optional<Quadratic> q = find_quadratic(*core::simplify(*b::sub(lhs.clone(), rhs.clone())), ctx);
    if (!q) return std::nullopt;
    ctx.rules.push_back("quadratic formula");
    StepLog* log = ctx.log;
    const bool plain = q->name == var;
    if (log && !plain)
        log->add("Substitute $" + q->name + " = " + tex(*q->inner) + "$", tex_eq0(*quadratic_expression(*q)),
                 "the equation is quadratic in $" + tex(*q->inner) + "$");

    // Solve g = r for each root r (for the unknown itself this just records the value).
    // A repeated root t = r (m = 2) repeats every solution of g = r: (x² + 1)² = 0 has ±i twice each.
    auto back = [&](const std::vector<ExprPtr>& roots, unsigned m = 1) {
        SolutionSet out = with_kind(Kind::None, var);
        for (const auto& r : roots) {
            StepLog::Group group(plain ? nullptr : log, "Substitute back", tex_eq(*q->inner, *r));
            SolutionSet one = solve_for(*q->inner, *r, ctx);
            for (auto& p : one.points) p.values.at(var).multiplicity *= m;
            for (auto& c : one.complex) c.multiplicity *= m;
            out = unite(out, one, var);
        }
        return out;
    };

    // Rational coefficients: the exact formula, as for polynomials.
    try {
        const BigRational a = algebra::exact_value(*q->a), bq = algebra::exact_value(*q->b), c = algebra::exact_value(*q->c);
        const algebra::RationalPolynomial p = primitive(algebra::RationalPolynomial({c, bq, a}));
        std::vector<Value> values;
        std::vector<ComplexValue> complex;
        quadratic_formula(p.coefficients()[2].numerator(), p.coefficients()[1].numerator(), p.coefficients()[0].numerator(),
                          q->name, 1, values, complex, log);
        if (plain) {
            SolutionSet out = one_variable(var, std::move(values), "");
            out.complex = std::move(complex);
            return out;
        }
        std::vector<ExprPtr> roots;
        for (const auto& v : values) roots.push_back(v.exact->clone());
        return back(roots, values.size() == 1 ? values[0].multiplicity : 1);
    } catch (const std::invalid_argument&) {   // not rational: symbolic below
    }

    const ExprPtr& A = q->a;
    const ExprPtr& B = q->b;
    const ExprPtr& C = q->c;
    const ExprPtr disc = core::simplify(*b::sub(b::pow(B->clone(), b::num(2)), b::mul(b::mul(b::num(4), A->clone()), C->clone())));
    if (log) {
        log->add("Use the quadratic formula", q->name + " = \\frac{-b \\pm \\sqrt{b^{2} - 4ac}}{2a}",
                 "with $a = " + tex(*A) + "$, $b = " + tex(*B) + "$, $c = " + tex(*C) + "$");
        log->add("Compute the discriminant", "\\Delta = b^{2} - 4ac = " + tex(*disc));
    }
    const ExprPtr two_a = b::mul(b::num(2), A->clone());
    auto roots_for = [&](int sign) {   // sign 0: the repeated root
        std::vector<ExprPtr> roots;
        if (sign == 0) roots.push_back(neat(*b::div(b::neg(B->clone()), two_a->clone())));
        else   // simplify only, so the discriminant under the root reads as it did in its own step
            for (int s : {-1, 1})
                roots.push_back(core::simplify(*b::div(s < 0 ? b::sub(b::neg(B->clone()), b::sqrt(disc->clone()))
                                                   : b::add(b::neg(B->clone()), b::sqrt(disc->clone())),
                                             two_a->clone())));
        return roots;
    };
    const char* const why[3] = {"a negative discriminant: no real roots", "a zero discriminant: one repeated root",
                                "a positive discriminant: two real roots"};

    // The discriminant is a number: one case.
    if (core::free_variables(*disc).empty() && core::free_variables(*A).empty()) {
        const int sign = comparator(*disc)(0);
        if (sign < 0) {
            SolutionSet out = with_kind(Kind::None, var);
            if (plain) {   // (-b ± i sqrt(-Δ)) / (2a)
                const ExprPtr re = neat(*b::div(b::neg(B->clone()), two_a->clone()));
                const ExprPtr im = neat(*b::div(b::sqrt(b::neg(disc->clone())), b::abs(two_a->clone())));
                const double r = core::evaluate_real(*re), i = core::evaluate_real(*im);
                out.complex.push_back({ExprRef(re->clone()), ExprRef(im->clone()), {r, -i}, 1});
                out.complex.push_back({ExprRef(re->clone()), ExprRef(im->clone()), {r, i}, 1});
                if (log) log->add("No real roots", q->name + " = " + tex_complex(*re, *im, "\\pm"), why[0]);
            } else if (log) {
                log->add("No real roots", "\\Delta < 0", why[0]);
            }
            return out;
        }
        std::vector<ExprPtr> roots = roots_for(sign);
        if (log) {
            std::vector<std::pair<ExprPtr, double>> shown;
            for (const auto& r : roots) shown.emplace_back(r->clone(), 0);
            log->add("Simplify", tex_values(q->name, shown), why[sign + 1]);
        }
        SolutionSet out = back(roots);
        if (plain && sign == 0)
            for (auto& p : out.points) p.values.at(var).multiplicity = 2;
        return out;
    }

    // Symbolic: one case per sign of the discriminant, and a ≠ 0 unless a is a number (a = 0 leaves b g + c = 0).
    SolutionSet out = with_kind(Kind::Cases, var);
    const bool a_symbolic = !core::free_variables(*A).empty();
    auto solve_case = [&](ExprPtr condition, const std::function<SolutionSet()>& solve) {
        StepLog::Group group(log, "Case", tex(*condition), "the answer depends on the parameters");
        const std::set<std::string> taken = ctx.taken;
        SolutionSet answer;
        try {
            answer = solve();
        } catch (const NotHandled& e) {
            answer = with_kind(Kind::Finite, var);
            answer.notes.push_back(e.what());
            out.notes.push_back("not solved when " + core::pretty(*condition) + ": " + e.what());
        }
        ctx.taken = taken;
        add_case(out, std::move(condition), std::move(answer));
    };
    auto with_a = [&](ExprPtr condition) {
        return a_symbolic ? core::simplify(*b::logical_and(b::ne(A->clone(), b::num(0)), std::move(condition))) : std::move(condition);
    };
    const bool disc_symbolic = !core::free_variables(*disc).empty();
    for (int sign : {1, 0, -1}) {
        if (!disc_symbolic && comparator(*disc)(0) != sign) continue;
        ExprPtr condition = sign > 0 ? b::gt(disc->clone(), b::num(0)) : sign == 0 ? b::eq(disc->clone(), b::num(0)) : b::lt(disc->clone(), b::num(0));
        solve_case(with_a(core::simplify(*condition)), [&]() {
            if (sign < 0) {
                if (!plain || ctx.options->domain != Domain::Complex) {
                    if (log) log->add("No real roots", "", why[0]);
                    return with_kind(Kind::None, var);
                }
                // over C: (-b ± i sqrt(4ac - b²)) / (2a)
                const ExprPtr re = core::simplify(*b::div(b::neg(B->clone()), two_a->clone()));
                const ExprPtr minus_disc = core::simplify(*b::sub(b::mul(b::mul(b::num(4), A->clone()), C->clone()),
                                                                  b::pow(B->clone(), b::num(2))));   // 4ac - b²
                const ExprPtr im = core::simplify(*b::div(b::sqrt(minus_disc->clone()), two_a->clone()));
                SolutionSet out = with_kind(Kind::Finite, var);
                for (int s : {-1, 1}) {   // real part first, as written by hand
                    Value v;
                    ExprPtr term = b::mul(im->clone(), b::imaginary());
                    v.exact = s < 0 ? b::sub(re->clone(), std::move(term)) : b::add(re->clone(), std::move(term));
                    v.numeric = v.imaginary = std::numeric_limits<double>::quiet_NaN();   // they depend on the parameters
                    Point p;
                    p.values[var] = std::move(v);
                    out.points.push_back(std::move(p));
                }
                if (log)
                    log->add("Complex roots", q->name + " = " + tex(*re) + " \\pm " + tex(*im) + "\\,i",
                             "a negative discriminant: two complex conjugate roots");
                return out;
            }
            std::vector<ExprPtr> roots = roots_for(sign);
            if (log) {
                std::vector<std::pair<ExprPtr, double>> shown;
                for (const auto& r : roots) shown.emplace_back(r->clone(), 0);
                log->add("Simplify", tex_values(q->name, shown), why[sign + 1]);
            }
            return back(roots);
        });
    }
    if (a_symbolic)
        solve_case(core::simplify(*b::eq(A->clone(), b::num(0))), [&]() {
            const ExprPtr linear = b::add(b::mul(B->clone(), q->inner->clone()), C->clone());
            if (log) log->add("Not quadratic", tex_eq0(*core::simplify(*linear)), "with $a = 0$ the square term drops out");
            return solve_for(*linear, *b::num(0), ctx);
        });
    if (out.cases.size() == 1) return *out.cases[0].answer;
    return out;
}

std::optional<SolutionSet> by_identities(const core::Expression& lhs_in, const core::Expression& rhs_in, Context& ctx) {
    ExprPtr lhs = core::simplify(lhs_in), rhs = core::simplify(rhs_in);
    bool in_lhs = core::contains_variable(*lhs, ctx.var), in_rhs = core::contains_variable(*rhs, ctx.var);
    if (!in_lhs && in_rhs) {
        std::swap(lhs, rhs);
        std::swap(in_lhs, in_rhs);
    }
    if (!in_lhs) {   // no unknown left: true for every value, or for none, depending on the parameters
        const ExprPtr same = core::simplify(*b::eq(lhs->clone(), rhs->clone()));
        if (core::free_variables(*same).empty()) {
            const bool holds = core::evaluate_value(*same).as_bool();
            return with_kind(holds ? Kind::All : Kind::None, ctx.var);
        }
        SolutionSet out = with_kind(Kind::Cases, ctx.var);
        out.cases.push_back({ExprRef(same->clone()), std::make_shared<SolutionSet>(with_kind(Kind::All, ctx.var))});
        out.cases.push_back({ExprRef(core::simplify(*b::ne(lhs->clone(), rhs->clone()))),
                             std::make_shared<SolutionSet>(with_kind(Kind::None, ctx.var))});
        return out;
    }
    if (++ctx.depth > 40) throw NotHandled("the identities went too deep");
    struct Leave {
        int& d;
        ~Leave() { --d; }
    } leave{ctx.depth};

    // The quadratic formula first (a x² + b x + c = 0, sin² x - sin x = 0); a product equal to zero is left to the
    // rule "u v = 0", which gives its factors' roots directly.
    const core::Apply* product = as_apply(*lhs, "mul");
    if (!(product && is_zero_literal(*rhs)))
        if (auto r = by_quadratic(*lhs, *rhs, ctx)) return r;
    if (auto r = try_rules(*lhs, *rhs, ctx)) return r;
    if (in_rhs) {   // the unknown on both sides: try the sides swapped (x = |x|), then lhs - rhs = 0
        if (auto r = try_rules(*rhs, *lhs, ctx)) return r;
        const ExprPtr f = core::simplify(*b::sub(lhs->clone(), rhs->clone()));
        const ExprPtr zero = b::num(0);
        if (auto r = try_rules(*f, *zero, ctx)) return r;
    }
    return std::nullopt;
}

bool has_parameters(const core::Expression& lhs, const core::Expression& rhs, const Context& ctx) {
    for (const auto* side : {&lhs, &rhs})
        for (const auto& n : core::free_variables(*side))
            if (n != ctx.var) return true;
    return false;
}

// Solve lhs = rhs for the unknown: directly when it stands alone, by the full dispatch when there are no
// parameters, and by identities otherwise.
SolutionSet solve_for(const core::Expression& lhs, const core::Expression& rhs, Context& ctx) {
    for (int side = 0; side < 2; ++side) {
        const core::Expression& l = side ? rhs : lhs;
        const core::Expression& r = side ? lhs : rhs;
        auto* v = dynamic_cast<const core::Variable*>(&l);
        if (v && v->name() == ctx.var && !core::contains_variable(r, ctx.var)) {
            SolutionSet out = with_kind(Kind::Finite, ctx.var);
            Point p;
            p.values[ctx.var] = value_of(r, ctx);
            // The unknown stands alone: show the value tidied, if that changes it (ln 8 / ln 2 is 3).
            const Value& value = p.values[ctx.var];
            if (ctx.log && value.is_exact() && tex(*value.exact) != tex(r))
                ctx.log->add("Simplify", tex_eq(*b::var(ctx.var), *value.exact));
            out.points.push_back(std::move(p));
            return out;
        }
    }
    if (!has_parameters(lhs, rhs, ctx)) return one_equation(lhs, rhs, ctx);
    if (auto r = by_identities(lhs, rhs, ctx)) return *r;
    throw NotHandled("no identity applies to " + core::pretty(*core::simplify(lhs)) + " = " + core::pretty(*core::simplify(rhs)));
}

std::string identities_method(const Context& ctx, const SolutionSet& out) {
    std::vector<std::string> names;
    for (const auto& r : ctx.rules)
        if (std::find(names.begin(), names.end(), r) == names.end()) names.push_back(r);
    std::string list;
    for (const auto& n : names) list += (list.empty() ? "" : ", ") + n;
    return std::string(out.is_exact() ? "exact" : "partly numeric") + ": identities (" + list + ")";
}

// Points where the equation as written can't be evaluated (a logarithm of a negative number, ...) are not solutions.
void drop_undefined(SolutionSet& out, const Equation& eq, const std::string& var, StepLog* log = nullptr) {
    if (out.kind != Kind::Finite) return;
    for (const auto& name : eq.variables())
        if (name != var) return;   // with parameters, whether it is defined depends on them
    std::vector<Point> kept;
    for (auto& p : out.points) {
        const Value& v = p.values.at(var);
        const auto defined = decide(*b::eq(eq.lhs->clone(), eq.rhs->clone()), var, v);
        if (defined == false && v.is_exact()) {
            core::Substitution sub;
            sub.bind(var, *v.exact);
            bool undefined = false;
            try {
                core::evaluate_real(*sub.apply(*eq.lhs));
                core::evaluate_real(*sub.apply(*eq.rhs));
            } catch (const std::exception&) {
                undefined = true;
            }
            if (undefined) {
                if (log) log->add("Discard a value", tex_eq(*b::var(var), *v.exact), "the equation is undefined there");
                out.notes.push_back(var + " = " + core::pretty(*v.exact) + " is left out: the equation is undefined there");
                continue;
            }
        }
        kept.push_back(std::move(p));
    }
    const bool dropped = kept.size() < out.points.size();
    out.points = std::move(kept);
    // Only an exact method proves there is nothing left; a numerical search may have missed roots.
    if (out.points.empty() && dropped && out.method.rfind("exact", 0) == 0) out.kind = Kind::None;
}

std::vector<ExprPtr> parse_assumptions(const SolveOptions& options) {
    std::vector<ExprPtr> out;
    for (const auto& text : options.assumptions) {
        const bool latex = options.syntax == Syntax::Latex ||
                           (options.syntax == Syntax::Auto && core::parse::looks_like_latex(text));
        ExprPtr e = latex ? core::parse::LatexParser().parse(text) : core::parse::Parser().parse(text);
        if (e->sort() != core::Sort::Bool())
            throw std::invalid_argument("an assumption must be a condition, like a > 0: " + text);
        out.push_back(std::move(e));
    }
    return out;
}

// With several symbols in one nonlinear equation and no unknowns given, the one of x, y, z, t that appears is the
// unknown and the rest are parameters (as in a^x = 1). Empty if that doesn't decide it.
std::string conventional_unknown(const std::set<std::string>& symbols) {
    std::string found;
    for (const char* name : {"x", "y", "z", "t"})
        if (symbols.count(name)) {
            if (!found.empty()) return "";
            found = name;
        }
    return found;
}
} // namespace

namespace {
// Domain::Complex: the non-real roots found along the way become solutions, after the real ones. Done last, because
// drop_poles and drop_undefined evaluate over the reals, where a complex value would count as undefined.
void include_complex(SolutionSet& out, const SolveOptions& options, const core::Expression& f) {
    if (options.domain != Domain::Complex || out.variables.size() != 1) return;
    if (out.kind == Kind::Cases) {
        for (auto& br : out.cases) {
            SolutionSet answer = *br.answer;
            include_complex(answer, options, f);
            br.answer = std::make_shared<SolutionSet>(std::move(answer));
        }
        return;
    }
    if (!out.complex.empty() && (out.kind == Kind::Finite || out.kind == Kind::None)) {
        for (const auto& c : out.complex) {
            Point p;
            p.values[out.variables[0]] = c.value();
            out.points.push_back(std::move(p));
        }
        out.complex.clear();
        out.kind = Kind::Finite;
        return;
    }
    bool polynomial = true;   // only polynomial equations are solved over C; say so for the rest
    try {
        algebra::polynomial_coefficients(f, out.variables[0]);
    } catch (const std::invalid_argument&) {
        polynomial = false;
    }
    if (!polynomial) out.notes.push_back("complex solutions are found for polynomial equations only; this one was solved over the reals");
}
} // namespace

SolutionSet solve(const std::string& text, const SolveOptions& options) {
    return solve(parse_equations(text, {}, options.syntax), options);
}

namespace {
// Whether e has a derivative of an unknown function: a diff node, or a primed name (y').
bool has_derivative(const core::Expression& e) {
    for (const auto& name : core::free_variables(e))
        if (!name.empty() && name.back() == '\'') return true;
    auto* a = dynamic_cast<const core::Apply*>(&e);
    if (!a) return false;
    if (a->op().name() == "diff") return true;
    for (const auto& k : a->args())
        if (has_derivative(*k)) return true;
    return false;
}
} // namespace

SolutionSet solve(const std::vector<Equation>& equations, const SolveOptions& options) {
    for (const auto& e : equations)
        if (has_derivative(*e.lhs) || has_derivative(*e.rhs))
            throw std::invalid_argument("this is a differential equation: solve it with diffeq::solve_ode "
                                        "(on the command line, ./example_ode)");
    std::set<std::string> symbols;
    for (const auto& e : equations)
        for (const auto& v : e.variables()) symbols.insert(v);
    std::vector<ExprPtr> fs;
    for (const auto& e : equations) fs.push_back(e.difference());

    std::vector<std::string> vars = options.variables;
    if (vars.empty()) {
        vars.assign(symbols.begin(), symbols.end());
        if (equations.size() == 1 && symbols.size() > 1) {
            bool linear = true;
            try {
                algebra::linear_coefficients(*fs[0], vars);
            } catch (const std::invalid_argument&) {
                linear = false;
            }
            const std::string unknown = conventional_unknown(symbols);
            if (!linear && !unknown.empty()) vars = {unknown};
        }
    }
    std::vector<std::string> parameters;
    for (const auto& s : symbols)
        if (std::find(vars.begin(), vars.end(), s) == vars.end()) parameters.push_back(s);

    Context ctx;
    ctx.options = &options;
    ctx.assumptions = parse_assumptions(options);
    ctx.taken = symbols;
    ctx.log = options.steps;

    if (!parameters.empty()) {   // symbolic parameters: one equation in one unknown, solved by identities
        std::string names;
        for (const auto& p : parameters) names += (names.empty() ? "" : ", ") + p;
        if (equations.size() != 1 || vars.size() != 1)
            throw std::invalid_argument("parameters (" + names + ") are supported only in one equation in one unknown");
        ctx.var = vars[0];
        try {
            auto out = by_identities(*equations[0].lhs, *equations[0].rhs, ctx);
            if (!out) throw NotHandled("no identity applies to it");
            out->variables = vars;
            out->method = identities_method(ctx, *out) + "; " + names + (parameters.size() == 1 ? " is a parameter" : " are parameters");
            drop_poles(*out, equations, ctx.var, ctx.log);
            drop_undefined(*out, equations[0], ctx.var, ctx.log);
            include_complex(*out, options, *fs[0]);
            return *out;
        } catch (const NotHandled& e) {
            throw std::invalid_argument("can't solve for " + ctx.var + " with parameters (" + names + "): " + e.what());
        }
    }

    // 1. Linear in the unknowns, with rational coefficients: exact, whatever the number of equations.
    std::vector<algebra::LinearForm> forms;
    try {
        for (const auto& f : fs) forms.push_back(algebra::linear_coefficients(*f, vars));
    } catch (const std::invalid_argument&) {
        forms.clear();
    }
    if (forms.size() == fs.size()) {
        SolutionSet out = linear_system(fs, vars, forms, ctx.log);
        if (vars.size() == 1) drop_poles(out, equations, vars[0], ctx.log);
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
    ctx.var = vars[0];
    SolutionSet out = one_equation(*equations[0].lhs, *equations[0].rhs, ctx);
    drop_poles(out, equations, vars[0], ctx.log);
    drop_undefined(out, equations[0], ctx.var, ctx.log);
    include_complex(out, options, *fs[0]);
    return out;
}

namespace {
// One equation in one unknown and no parameters, by shape. Identities come after the exact polynomial and rational
// methods (which find every root) and before the numerical ones.
SolutionSet one_equation(const core::Expression& lhs, const core::Expression& rhs, Context& ctx) {
    const std::string& var = ctx.var;
    const ExprPtr fp = core::simplify(*b::sub(lhs.clone(), rhs.clone()));
    const core::Expression& f = *fp;
    StepLog* log = ctx.log;
    const bool rhs_zero = is_zero_literal(*core::simplify(rhs));

    // 2. A polynomial with rational coefficients.
    try {
        const auto p = algebra::to_rational_polynomial(f, var);
        if (p.is_zero()) {
            if (log) log->add("Simplify", "0 = 0", "the equation holds for every $" + var + "$");
            SolutionSet out = with_kind(Kind::All, var);
            out.method = "exact: the equation holds identically";
            return out;
        }
        // The standard form, unless the equation is already written that way.
        const ExprPtr standard = shown_polynomial(p, var);
        if (log && !(rhs_zero && core::simplify(lhs)->equals(*standard)))
            log->add(rhs_zero ? "Expand and collect like terms" : "Move everything to one side", tex_eq0(*standard));
        // Only the powers 0, k and 2k (k > 1): a quadratic in x^k, solved by substituting t = x^k.
        const auto& c = p.coefficients();
        const std::size_t k = (c.size() - 1) / 2;
        bool in_power = k > 1 && c.size() == 2 * k + 1 && c[k].sign() != 0;
        for (std::size_t i = 1; in_power && i < c.size() - 1; ++i) in_power = i == k || c[i].sign() == 0;
        // Not when t would be complex (x^4 + x^2 + 1): factoring then finds every root, the non-real ones included.
        if (in_power && (c[k] * c[k] - BigRational(4) * c[2 * k] * c[0]).sign() < 0) in_power = false;
        if (in_power)
            if (auto out = by_quadratic(*standard, *b::num(0), ctx)) {
                out->method = identities_method(ctx, *out);
                return *out;
            }
        return rational_polynomial(p, var, log);
    } catch (const std::invalid_argument&) {
    }
    // 3. A rational equation with rational coefficients.
    try {
        return rational_equation(algebra::to_rational_function(f, var), var, log);
    } catch (const std::invalid_argument&) {
    }
    // 4. Identities: isolate the unknown (2^x = 8, sin(x) = 1/2, |2x - 1| = 3). An attempt that fails leaves no steps.
    {
        const std::size_t used = ctx.rules.size();
        const std::optional<StepLog::Checkpoint> mark = log ? std::optional<StepLog::Checkpoint>(log->checkpoint()) : std::nullopt;
        try {
            if (auto out = by_identities(lhs, rhs, ctx)) {
                if (ctx.depth == 0) out->method = identities_method(ctx, *out);
                return *out;
            }
        } catch (const NotHandled&) {
        }
        ctx.rules.resize(used);
        if (log) log->rollback(*mark);
    }
    // 5. One square root: isolate it and square.
    if (auto out = radical_equation(f, var, log)) return *out;
    // 6. A polynomial with real coefficients.
    try {
        const auto p = algebra::from_expression(f, var);
        if (!p.is_zero()) {
            if (log && !rhs_zero) log->add("Move everything to one side", tex_eq0(f));
            return real_polynomial(p, var, log);
        }
    } catch (const std::invalid_argument&) {
    }
    // 7. Anything else.
    return numerical(f, var, *ctx.options, log);
}
} // namespace

} // namespace solve
} // namespace cppmath
