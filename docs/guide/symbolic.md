# Using the symbolic engine

How to use cppmath's symbolic expressions: parse text into a tree, look at it, compute with it, and solve equations. How the pieces are built is in [docs/architecture/core.md](../architecture/core.md).

Every snippet here is compiled and checked by `tests/guide/test_guide.cpp`, so the outputs shown are real. Each one assumes:

```cpp
#include "cppmath/core/parse/Parser.hpp"   // and the headers named in each section
using namespace cppmath;
using namespace cppmath::core;
parse::Parser parser;                      // the standard vocabulary: numbers, sets, logic, sums, ...
```

To try equations without writing code, build the command-line solver: `make example_solve`, then `./example_solve "x^2 = 2"`, or run `./example_solve` alone to type problems interactively. It also reads LaTeX, `./example_solve '\frac{1}{x} = 5'`, and answers in LaTeX (section 10).

## 1. Parsing

`parser.parse(text)` returns an `ExprPtr` (`std::unique_ptr<Expression>`), the root of an immutable tree.

```cpp
auto e = parser.parse("2x^2 - 3x + 1");
e->toString();   // "(((2 * (x ^ 2)) - (3 * x)) + 1)"
```

- **Arithmetic:** `+ - * / ^` with the usual precedence; `^` groups to the right, and `-x^2` is `-(x^2)`.
- **Implicit products:** `2x` and `3(x + 1)`, written with no space, mean `2*x` and `3*(x + 1)`.
- **Functions and constants:** `sin cos tan exp log sqrt abs`, `n!`; `pi`, `e`, `inf`, and `i`, the imaginary unit (`3 + 2i`; `\mathrm{i}` in LaTeX too). A binder may still use `i` as its variable: in `sum(i, 1, n, i^2)` it is the index.
- **Relations and logic:** `< <= > >= = !=`, `and or not`, and `if(c, a, b)`.
- **Sets:**
  - literals: `[0, 1)`, `(a, b]`, `{1, 2, 3}`, `∅`, `ℝ`;
  - operators: `U ∩ \ in subset`, `complement(A)`, `cardinality(A)`;
  - set-builder notation: `{x in A | P}`.
- **Binders:** `sum(i, 1, n, i^2)`, `prod(...)`, `integral(t, 0, 1, t^2)`, `forall(x, A, P)`, `exists(...)`, `lambda(x, x^2)`. The first argument names the bound variable.
- **Unicode:** the symbols themselves work too (`∈ ∪ ≤ ∑ ∫ π λ ...`), and names can be Greek or carry subscripts (`θ`, `x₁`).

Every variable is a real number unless you say otherwise, because the sort can't be read from the text:

```cpp
auto s = parser.parse("x in [0, 1) U {5} and A subset B", {{"A", Sort::Set()}, {"B", Sort::Set()}});
s->sort().name();   // "Bool"
```

Malformed text throws `parse::ParseError` (an `std::invalid_argument`). Its `what()` starts with `line:column:`, and `span()` gives the position.

## 2. Printing

| Function | Output |
|---|---|
| `toString()` | canonical and fully parenthesised; parsing it gives back an equal tree |
| `pretty(expr)` (`Printer.hpp`) | only the parentheses precedence needs |

```cpp
pretty(*e);   // "2 * x ^ 2 - 3 * x + 1"
```

## 3. Building trees in code

`core::build` (`Builders.hpp`) has a constructor for each standard operator. Trees compare by structure with `equals`, which ignores the names of bound variables.

```cpp
auto t = build::add(build::mul(build::num(2), build::var("x")), build::num(1));
t->toString();                          // "((2 * x) + 1)"
t->equals(*parser.parse("2*x + 1"));    // true
```

`free_variables(expr)` (`Analysis.hpp`) lists the variables a value is needed for. For `sum(i, 1, n, i*x)` that is `n` and `x`, because `i` is bound.

## 4. Evaluating

An expression gets a value from an *interpretation*, which says what each operator means, and an `Environment`, which binds the variables.

| Function | Carrier | Header |
|---|---|---|
| `evaluate_real(expr, env)` | `double` | `RealInterpretation.hpp` |
| `evaluate_exact(expr)` | `Rational` (64-bit; throws on overflow) | `Rational.hpp` |
| `evaluate_complex(expr, env)` | `std::complex<double>`, with `i` the imaginary unit | `ComplexInterpretation.hpp` |
| `evaluate_value(expr, env)` | `Value`: real, bool, set, function | `ValueInterpretation.hpp` |
| `linalg::evaluate_linear(expr)` | `Value` with vectors and matrices | `linalg/interpretation.hpp` |
| `evaluate(expr, finite_field_interpretation(field), env)` | F_p | `abstract_algebra/field/FieldInterpretation.hpp` |

```cpp
Environment<double> env;
env.bind("x", 3);
evaluate_real(*e, env);                                     // 10
evaluate_exact(*parser.parse("1/3 + 1/6")).toString();      // "1/2"
evaluate_complex(*parser.parse("(1 + 2i)(3 - i)"));         // (5, 5): 5 + 5i

Environment<Value> venv;
venv.bind("x", Value::real(5));
evaluate_value(*parser.parse("x in [0, 1) U {5}"), venv).as_bool();     // true
evaluate_value(*parser.parse("{t in {1, 2, 3, 4} | t > 2}")).toString(); // "{3, 4}"
```

- **Vectors and matrices** need linalg's vocabulary, so pass its signature to the parser:
  ```cpp
  auto m = parse::Parser(linalg::signature()).parse("[[1, 2], [3, 4]] * vec(1, 1)");
  linalg::as_vector(linalg::evaluate_linear(*m));   // (3, 7)
  ```
  `det(A)`, `inverse(A)` and `solve(A, b)` use the LU decomposition; in C++ they are `linalg::determinant` and so on, in `linalg/decomposition.hpp`, with QR least squares and Cholesky beside them ([architecture](../architecture/linalg.md)).
  ```cpp
  linalg::evaluate_linear(*parse::Parser(linalg::signature()).parse("det([[1, 2], [3, 4]])")).as_real();   // -2
  linalg::solve(linalg::Matrix<double>{{2, 1}, {1, 3}}, linalg::Vector{3, 5});                                // (0.8, 1.4)
  ```
  On a matrix, `exp`, `log` and `sqrt` are the matrix functions (`linalg/matrix_functions.hpp`), not entrywise; eigenvalues are in `linalg/eigen.hpp`.
  ```cpp
  linalg::evaluate_linear(*parse::Parser(linalg::signature()).parse("exp([[0, 1], [0, 0]])")).toString();   // "[[1, 1], [0, 1]]"
  linalg::eigenvalues(linalg::Matrix<double>{{0, -1}, {1, 0}});                                              // i, -i
  ```
  **The fundamental theorem of linear algebra** (`linalg/subspaces.hpp`):
  - `fundamental_subspaces(A)` gives exact bases of the four subspaces, for `BigRational` entries: the column space, row space, null space and left null space. Their dimensions are r, r, n − r and m − r (rank–nullity), and the null spaces are orthogonal to the row and column spaces.
  - `orthonormal_subspaces(A)` gives orthonormal bases from the SVD (`linalg/svd.hpp`: `svd`, `rank`, `pseudo_inverse`).
  ```cpp
  linalg::svd(linalg::Matrix<double>{{1, 2}, {2, 4}}).rank();   // 1: one nonzero singular value, 5
  ```
- **Complex numbers:** `evaluate_complex` takes principal values, as `std::complex` does: sqrt(-4) = 2i, log(-1) = πi. `simplify` knows i² = -1 and the other powers of i. Over the reals `i` has no value, so `evaluate_real` throws for it.
- **Errors:** a bad domain (`1/0`, `log(-1)`) throws `std::invalid_argument`. An unbound variable, or an operator the interpretation doesn't define, throws `std::out_of_range`.

## 5. Simplifying

`simplify(expr)` (`Simplify.hpp`) applies identities and exact arithmetic, and keeps irrational values symbolic. `combine_like_terms` also collects terms and factors.

```cpp
pretty(*simplify(*parser.parse("0*y + x*1 + 2/4")));               // "x + 1 / 2"
pretty(*combine_like_terms(*parser.parse("x + 2*x*y + x - y*x")));   // "2 * x + x * y"
```

Both treat identities as always valid, so `0 * log(0)` becomes `0`. The result equals the input wherever the input is defined.

**Complex numbers** (`Complex.hpp`): `rectangular(expr)` writes an expression in `i` as a + bi, taking every variable to be real.
- It multiplies out products and divides by the conjugate.
- It uses **Euler's formula**, e^{a+bi} = eᵃ(cos b + i sin b), and **De Moivre's formula**, (cos u + i sin u)ⁿ = cos nu + i sin nu.
- `euler(expr)` applies Euler's formula alone, wherever it fits, and leaves the rest as it is.
- `simplify` uses Euler's formula only where the value comes out exact, so e^{iπ} = −1.

```cpp
pretty(*rectangular(*parser.parse("(1 + 2i)(3 - i)")));          // "5 + 5 * i"
pretty(*rectangular(*parser.parse("exp(i*x) + exp(-i*x)")));     // "2 * cos(x)"
pretty(*euler(*parser.parse("exp(i*x)")));                       // "cos(x) + i * sin(x)"
pretty(*simplify(*parser.parse("exp(i*pi)")));                   // "-1": Euler's identity
```

In the API, `simplify` writes any input with `i` in this form, with the formulas it used as steps.

## 6. Substituting

A `Substitution` (`Substitution.hpp`) replaces variables, all at once. It never lets a binder capture a variable: it renames the bound one instead.

```cpp
Substitution sub;
sub.bind("x", *parser.parse("t + 1"));
pretty(*sub.apply(*e));   // "2 * (t + 1) ^ 2 - 3 * (t + 1) + 1"
```

## 7. Differentiating and integrating

`calculus::differentiate(expr, var)` (`calculus/diff.hpp`) returns the derivative, already simplified. It handles the chain rule, `sum`, `if`, and `integral`: by the **fundamental theorem of calculus** (d/dx ∫ₐˣ f(t) dt = f(x), and f(g(x)) g'(x) for an upper bound g(x)), or by Leibniz's rule when the integrand depends on x too.

`calculus::antiderivative(expr, var)` (`calculus/integrate.hpp`) goes the other way, without the constant.
- **Rules,** tried in order: linearity, a table of standard integrals, partial fractions for rational functions, substitution (f = g(u)·u'), and integration by parts.
- **No rule:** it throws, as for exp(x²), which has no elementary antiderivative.

```cpp
pretty(*calculus::differentiate(*parser.parse("x^3 * sin(x)"), "x"));   // "3 * x ^ 2 * sin(x) + x ^ 3 * cos(x)"
pretty(*calculus::antiderivative(*parser.parse("x * exp(x)"), "x"));     // "x * exp(x) - exp(x)"
pretty(*calculus::antiderivative(*parser.parse("2*x*cos(x^2)"), "x"));   // "sin(x ^ 2)"
pretty(*calculus::differentiate(*parser.parse("integral(t, 0, x^2, sin(t))"), "x"));   // "sin(x ^ 2) * (2 * x)"
```

For differential equations, a third argument says which variables are unknown functions of which, so d/dx y is y'.

```cpp
calculus::differentiate(*parser.parse("x * y"), "x", {{"y", {"x"}}})->toString();   // "(y + (x * diff(y, x)))"
```

`calculus::definite_integral(f, x, a, b)` integrates over an interval. It first splits the interval where the integrand, or its antiderivative, is not continuous (`calculus/continuity.hpp`), since the fundamental theorem needs continuity. Then each piece is integrated: exactly through the antiderivative, with limits at the bounds (so `inf` and singular ends work), and always checked by numerical quadrature, which is also the fallback. `double_integral` does rectangles.

```cpp
pretty(*calculus::definite_integral(*parser.parse("x * exp(-x)"), "x", *parser.parse("0"), *parser.parse("inf")).value);   // "1"
calculus::definite_integral(*parser.parse("exp(-x^2)"), "x", *parser.parse("0"), *parser.parse("1")).numeric;            // 0.746824..., numerically
```

Bounds or an integrand with other letters give F(b) − F(a) by substitution (the fundamental theorem again), valid where the integrand is continuous between the bounds:

```cpp
pretty(*calculus::definite_integral(*parser.parse("sin(t)"), "t", *parser.parse("0"), *parser.parse("x")).value);   // "1 - cos(x)"
```

### Several variables

`calculus/multivariable.hpp` has `gradient`, `jacobian`, `hessian`, `divergence`, `laplacian` and `curl`. They return expressions (an `ExpressionVector`, or an `ExpressionMatrix` row by row), and `calculus::evaluate` turns them into a `linalg::Vector` or `linalg::Matrix<double>` at a point.

```cpp
calculus::ExpressionVector F;
F.push_back(parser.parse("x^2 + y^2 - 4"));
F.push_back(parser.parse("x * y - 1"));
calculus::ExpressionMatrix J = calculus::jacobian(F, {"x", "y"});   // [[2 * x, 2 * y], [y, x]]
pretty(*calculus::laplacian(*parser.parse("x^2 - y^2"), {"x", "y"}));   // "0": harmonic
```

**Line integrals** (`calculus/line_integral.hpp`) run along a `Curve`: components x_i(t) for t from a to b.
- **`line_integral(F, vars, C)`** is ∫_C F·dr.
  - When F has a potential f (`potential`, which checks that the Jacobian is symmetric), it is the **gradient theorem**: f(end) − f(start), exactly, whatever the path. The answer is checked against the parametrised integral, which catches a field like (−y, x)/(x² + y²) whose potential breaks around a hole.
  - Otherwise it is ∫ₐᵇ F(r(t))·r′(t) dt.
- **`scalar_line_integral(f, vars, C)`** is ∫_C f ds; with f = 1 it is the curve's length.
- **`green_rectangle`** gives the circulation around a rectangle by **Green's theorem**: ∬ (∂Q/∂x − ∂P/∂y) dA.

```cpp
calculus::ExpressionVector G;
G.push_back(parser.parse("2*x*y"));
G.push_back(parser.parse("x^2 + 3*y^2"));
calculus::Curve C{{}, "t", parser.parse("0"), parser.parse("1")};
C.point.push_back(parser.parse("t^2"));
C.point.push_back(parser.parse("2*t^3"));
pretty(*calculus::line_integral(G, {"x", "y"}, C).value);   // "10": f = x²y + y³, so f(1, 2) - f(0, 0)
```

### Taylor polynomials

`calculus::taylor(f, var, point, n)` (`calculus/taylor.hpp`) gives the Taylor polynomial of degree n, with exact coefficients. `taylor_coefficients` gives the coefficients alone, and `taylor_polynomial` gives them as an exact `algebra::Polynomial`.

```cpp
pretty(*calculus::taylor(*parser.parse("exp(x)"), "x", *parser.parse("0"), 3));   // "1 + x + x ^ 2 / 2 + x ^ 3 / 6"
pretty(*calculus::taylor(*parser.parse("log(x)"), "x", *parser.parse("1"), 2));   // "x - 1 - (x - 1) ^ 2 / 2"
```

### Limits

`calculus::limit(f, var, point, side)` (`calculus/limit.hpp`) finds limits at finite points or `inf` / `-inf`, from both sides or one (`Side::Left`, `Side::Right`).
- **How:** the limit laws, and L'Hôpital's rule for the indeterminate forms (0/0, ∞/∞, 0·∞, ∞ − ∞, 1^∞, 0⁰, ∞⁰).
- **Checking:** each answer is compared with a numerical extrapolation. When no rule applies, the numerical value is the answer, marked `exact = false`.
- **No limit:** it throws `std::domain_error` when the limit doesn't exist, as for 1/x at 0 or sin(1/x).

```cpp
auto r = calculus::limit(*parser.parse("sin(x)/x"), "x", *parser.parse("0"));
pretty(*r.value);   // "1"
r.method;           // "L'Hôpital's rule (1 time)"
pretty(*calculus::limit(*parser.parse("(1 + 1/x)^x"), "x", *parser.parse("inf")).value);   // "e"
```

## 8. Integers and polynomials

`algebra/expression.hpp` turns expressions in one variable into `Polynomial`s, and back.

```cpp
auto p = algebra::from_expression(*parser.parse("(x - 1)*(x + 2)"), "x");   // double coefficients
p.toString();                                                             // "(((x ^ 2) + x) - 2)"
algebra::real_roots(p);                                                   // {-2, 1}
pretty(*algebra::collect(*parser.parse("a*x + b*x + x^2"), "x"));        // "x ^ 2 + (a + b) * x"
```

**Integers: the fundamental theorem of arithmetic** (`number_theory/factorization.hpp`).
- **The theorem:** every integer n > 1 is a product of primes, uniquely up to order. `number_theory::factorize(n)` gives that product for a `BigInteger` of any size.
- **Corollaries:** `divisors`, `divisor_count` (τ), `divisor_sum` (σ), `totient` (φ), and `power_part(n, k)`, which writes n = aᵏ·b with b free of k-th powers. The solver uses it to write √48 as 4√3, with the factorisation as a step.

```cpp
number_theory::factorize(number_theory::BigInteger(360)).toString();   // "2^3 * 3^2 * 5"
number_theory::power_part(number_theory::BigInteger(72), 2);           // (6, 2): √72 = 6√2
```

**Polynomials:**
- **Exact coefficients:** `algebra::to_rational_polynomial` keeps them exact (`BigRational`).
- **Factoring:** `algebra::factor_rational` factors over ℚ; `factor_rational` of x⁴ − 1 has 3 irreducible factors.
- **Roots:** `algebra/roots.hpp` gives complex roots and multiplicities, for real or complex coefficients.
- **The fundamental theorem of algebra:** `algebra::factor_over_complex(p)` writes p as a_n (z − r₁)^m₁ ⋯ (z − r_k)^m_k, numerically. The multiplicities add up to the degree, and that is checked.

```cpp
auto f = algebra::factor_over_complex(algebra::Polynomial<double>({1, 0, 0, 1}));   // z³ + 1
f.degree();   // 3: the roots -1 and 1/2 ± (√3/2) i
algebra::complex_roots(algebra::Polynomial<std::complex<double>>({{0, -1}, 0, 1}));   // z² - i: ±(√2/2)(1 + i)
```

**Irreducible, prime and coprime** (`algebra/irreducible.hpp`):
- **Irreducible** means p is not a unit and has no factorisation into two non-units. Which polynomials are irreducible depends on the coefficients: `algebra::is_irreducible(p, Over::Integers | Rationals | Reals | Complex)` decides it exactly for rational coefficients.
  - Over ℝ, degree 1, or degree 2 with a negative discriminant.
  - Over ℂ, degree 1.
  - Over ℤ, a common integer factor counts too, since 2 is not a unit there.
- **Prime** is the same as irreducible in these rings: `is_prime`.
- **Coprime** means the gcd is a nonzero constant, which no larger field changes: `coprime(a, b)`.
- **Bézout's identity:** `extended_gcd(a, b)` gives `s`, `t` with s·a + t·b = gcd(a, b), over any exact field (ℚ, F_p).
- **Factoring over ℝ:** `factor_over_reals` splits p into linear factors and irreducible quadratics, numerically.

```cpp
auto p = algebra::to_rational_polynomial(*parser.parse("x^2 - 2"), "x");
algebra::is_irreducible(p, algebra::Over::Rationals);   // true
algebra::is_irreducible(p, algebra::Over::Reals);       // false: (x - √2)(x + √2)
auto a = algebra::to_rational_polynomial(*parser.parse("x^2 - 1"), "x"), b = algebra::to_rational_polynomial(*parser.parse("x - 2"), "x");
algebra::coprime(a, b);                                 // true; extended_gcd(a, b) gives s a + t b = 1
```

## 9. Solving

`solve::solve(text)` (`solve/solve.hpp`) is the entry point. It takes one equation, or several separated by `;` or new lines, and picks a method by the equations' shape.

```cpp
solve::solve("x^2 - x - 1 = 0").toString();      // "x = (1 - sqrt(5)) / 2 or x = (1 + sqrt(5)) / 2"
solve::solve("2x + y = 1; x - y = 2").toString(); // "x = 1, y = -1"
solve::solve("x^2 + 4 = 0").complexToString();    // "x = -2i or x = 2i" (and toString() is "no solution")
solve::SolveOptions over_c;
over_c.domain = solve::Domain::Complex;
solve::solve("x^3 = 1", over_c).toString();
// "x = 1 or x = -(1 / 2) - sqrt(3) / 2 * i or x = -(1 / 2) + sqrt(3) / 2 * i": all three roots, the real one first
```

| Shape | Method | Answer |
|---|---|---|
| linear in the unknowns, any number of equations | Gaussian elimination over ℚ | exact: a point, none, all, or a family with free variables |
| one quadratic equation, rational coefficients | the quadratic formula, by the sign of the discriminant | exact |
| one polynomial equation, rational coefficients | factoring over ℚ (a quadratic in x^k is substituted first) | exact for linear and quadratic factors; numeric for higher degrees |
| one rational equation, rational coefficients | denominators cleared, then factoring | exact; poles left out |
| one equation the identities can undo (`2^x = 8`, `sin(x) = 1/2`, `\|2x - 1\| = 3`) | identities, case by case (section 11) | exact, including periodic families |
| one polynomial equation, other real coefficients | polynomial root finding | numeric |
| anything else in one unknown | sign changes on [−100, 100], refined by Brent's method | numeric, possibly incomplete |

The returned `SolutionSet` holds:
- `kind`: `None`, `Finite`, `All`, `Parametric`, `Cases` (the answer depends on parameters) or `Condition` (an inequality left unsolved);
- `points`: each variable's value as an exact `Expression` (when there is one), its `numeric` value, and its `multiplicity`;
- `method`: how the answer was found;
- `notes`: caveats, such as a numerical search that can miss roots;
- `complex`: for a polynomial equation, its non-real roots. They aren't solutions (the solver works over the reals), but by the fundamental theorem of algebra they and the real roots make up the degree, and a step says so;
- `integers`: names such as `k` in a periodic family (`x = 2k`), which range over the integers;
- `cases`: for `Cases`, a condition on the parameters and the answer under it.

`SolveOptions` names the unknowns, sets the numerical search interval, states assumptions about parameters, and chooses the `domain`: `Real` (the default) or `Complex`. Over ℂ every root of a polynomial equation is a solution (n of them for degree n, counted with multiplicity), real ones first; a complex value has its imaginary part in `Value::imaginary`. Other equations are still solved over ℝ, with a note. On the command line, `./example_solve --complex "x^3 = 1"`; in the API, `{"domain": "complex"}`.

**Not supported yet** (each throws `std::invalid_argument`): inequalities, nonlinear systems, and parameters in a system or in an equation no identity applies to.

## 10. LaTeX

Expressions can also be read and written as LaTeX. `parse::LatexParser` (`parse/LatexParser.hpp`) builds the same trees as `parse::Parser`, and `latex(expr)` (`Printer.hpp`) writes them back. So LaTeX goes in, the computation is the same, and LaTeX comes out.

```cpp
parse::LatexParser tex;
tex.parse("\\frac{1}{x} = 5")->equals(*parser.parse("1/x = 5"));   // true
latex(*parser.parse("sqrt(2)/2 + x^2"));                             // "\\frac{\\sqrt{2}}{2} + x^{2}"
solve::solve("\\frac{1}{x} = 5").toLatex();                         // "x = \\frac{1}{5}"
```

| You write | It means |
|---|---|
| `\frac{a}{b}`, `a^{b}`, `\sqrt{x}`, `\sqrt[3]{x}` | a/b, a^b, sqrt(x), x^(1/3) |
| `2x`, `xy`, `x(y+1)` | products: in LaTeX each letter is its own variable |
| `\sin x`, `\sin(x)`, `\sin^2 x`, `\ln x`, `e^{x}` | functions; the backslash may be left out (`sin x`) |
| `\arcsin x`, `\sin^{-1} x`, `\arctan x` | the inverse functions asin, atan (and acos) |
| `\left| x \right|`, `n!`, `\pi`, `\infty` | abs(x), factorial, the constants |
| `\le \ne \in \cup \cap \setminus \land \lor \lnot`, `\{1, 2\}`, `[0, 1)` | relations, logic and sets |
| `\sum_{i=1}^{n} i^2`, `\int_{0}^{1} t^2 \, dt` | binders: the sum's body runs to the next + or -; the integral's ends at `dt` |
| `\theta`, `x_1`, `v_{max}`, `\operatorname{rate}` | the names θ, x₁, v_max, rate |
| `\operatorname{if}(c, a, b)` | any operator without a LaTeX form of its own |

- **Choosing a syntax:** `solve(text)` and `solve::parse_equations` pick a reader by themselves. Text with a backslash command or a braced script (`^{`, `_{`) is LaTeX; anything else is plain. `SolveOptions::syntax` forces one.
- **Separating equations:** in LaTeX, `\\` separates equations as `;` does. `$…$` delimiters, `\begin{aligned}` environments and `&` are ignored.
- **Output:** `SolutionSet::toLatex()` and `Equation::toLatex()` write LaTeX, and `example_solve` answers LaTeX input in LaTeX, or any input with `--latex`.
- **Not read yet:** `\forall`, `\lambda` and `\begin{cases}` (which can be written `\operatorname{forall}(x, A, P)` and so on).

## 11. Parameters and identities

An equation with letters besides the unknown is solved for the unknown, with one answer per case of the other letters (the **parameters**). With no unknown named, a single nonlinear equation is solved for whichever of `x`, `y`, `z`, `t` it contains. Linear systems are unchanged: every letter is an unknown.

```cpp
solve::solve("a^{x} = 1").toString();
// "if a != 1 and a != -1: x = 0; if a = 1: every value of x is a solution; if a = -1: x = 2 * k (k an integer)"
solve::solve("x^{2} = a").toString();
// "if a > 0: x = sqrt(a) or x = -sqrt(a); if a = 0: x = 0; if a < 0: no solution"
solve::SolveOptions o;
o.assumptions = {"a > 1"};
solve::solve("a^{x} = 1", o).toString();       // "x = 0"
solve::solve("\sin x = \frac{1}{2}").toString();
// "x = pi / 6 + 2 * k * pi or x = 5 * pi / 6 + 2 * k * pi (k an integer)"
```

These come from a book of **identities** (`solve/identities.hpp`), written in LaTeX in `src/solve/rules.cpp`. Each has a pattern and a case for every region of its parameters:

| Identity | Cases |
|---|---|
| `a^{u} = 1`, `a^{u} = b`, `a^{u} = a^{v}`, `e^{u} = b` | by the sign of a and b, and whether a is 0 or ±1 |
| `\ln u = b`, `\ln u = \ln v`, `\log_{a} u = b` | a > 0 and a ≠ 1, or undefined |
| `u^{2} = b`, `u^{n} = b`, `\sqrt{u} = b`, `\left\|u\right\| = b`, `\left\|u\right\| = \left\|v\right\|`, `u v = 0` | the sign of b, the parity of n |
| `\sin u = b`, `\cos u = b`, `\tan u = b` | \|b\| > 1, b = ±1, b = 0, the rest; periodic families |
| `u + c = b`, `u - c = b`, `c - u = b`, `-u = b`, `c u = b`, `\frac{u}{c} = b`, `\frac{c}{u} = b` | isolation moves; c = 0 is its own case |

**The quadratic formula** comes before the identities. An equation a g² + b g + c = 0 is solved for g by the formula, then g = each root is solved in turn. Here g is the unknown, a power of it (`u^{6} - 3u^{3} + 2 = 0` is quadratic in u³), or a function of it (eˣ, sin x, 2ˣ; 4ˣ counts as (2ˣ)²). Square roots are left to the radical method. With symbolic coefficients there is a case for each sign of the discriminant, and one for a = 0:

```cpp
solve::solve("x^{2} + b x + 1 = 0").toString();
// "if b ^ 2 - 4 > 0: x = (-b - sqrt(b ^ 2 - 4)) / 2 or x = (sqrt(b ^ 2 - 4) - b) / 2; if b ^ 2 - 4 = 0: x = -(b / 2); if b ^ 2 - 4 < 0: no solution"
solve::solve("e^{2x} - 3e^{x} + 2 = 0").toString();   // "x = 0 or x = log(2)", with t = e^x
```

- **How it works:** the solver matches the equation against the patterns, where `u` and `v` stand for anything containing the unknown and other letters for anything free of it. It takes the case that holds, and solves the resulting equation again, so `3 \cdot 2^{x} - 3 = 0` becomes `2^{x} = 1`, then `x = 0`.
- **Numbers or symbols:** when the parameters are numbers, one case applies (`2^{x} = 8` gives `x = 3`). When they are letters, every case is listed, and `SolveOptions::assumptions` (`"a > 0"`, in either syntax) removes the cases it rules out.
- **Conventions:** 0⁰ = 1, and a negative base takes integer exponents only, as in `std::pow`.
- **Command line:** `./example_solve --assume "a > 0" 'a^{x} = b'`, and `--for a` to choose the unknown.

## 12. Differential equations

`diffeq::solve_ode(text)` (`diffeq/solve.hpp`) solves an ordinary differential equation, with or without conditions, separated by `;`:

```cpp
diffeq::solve_ode("y' = -2y; y(0) = 1").toString();                // "y = exp(-(2 * x))"
diffeq::solve_ode("y'' + y = sin(x)").toString();
// "y = C₁ * cos(x) + C₂ * sin(x) - 1 / 2 * x * cos(x)"
diffeq::solve_ode("y' = y^2").toString();                          // "y = -(1 / (x + C₁))"
diffeq::solve_ode("\\frac{dy}{dx} = 3y \\\\ y(0) = 2").toLatex();   // "y = 2e^{3x}"
diffeq::existence_uniqueness(diffeq::parse_problem("y' = sqrt(abs(y)); y(0) = 0")).verdict;   // Verdict::Exists: not unique
```

**Existence and uniqueness** (`diffeq/existence.hpp`): `existence_uniqueness` checks Picard–Lindelöf for a first-order initial value problem.
- **Unique:** f and ∂f/∂y are continuous near the initial point, so there is exactly one solution, on an interval it reports.
- **Exists:** only f is continuous, so by Peano there is a solution, but perhaps more than one: y′ = √|y| with y(0) = 0 has y = 0 and y = x²/4.
- **Unknown:** neither theorem applies.

`solve_ode` adds a note when the answer may not be the only one.

- **Writing derivatives:** `y'` and `y''` in both syntaxes, `diff(y, x)` in plain text, and `\frac{dy}{dx}`, `\frac{d^{2}y}{dx^{2}}` in LaTeX. `y(x)` may be written for y.
  - **The variable** is the one in a derivative or in `y(t)`, or else x, or else t; `ProblemOptions` can name it.
  - **Conditions** look like `y(0) = 1` and `y'(0) = 0`.
- **Methods,** in order:

  | Equation | Method | Answer |
  |---|---|---|
  | y' + p(x) y = q(x) | integrating factor | explicit |
  | y' = A(x) B(y) | separation of variables | explicit if y can be isolated, else implicit; constant solutions in `notes` |
  | M(x, y) + N(x, y) y' = 0 with ∂M/∂y = ∂N/∂x | exact equation | implicit Φ(x, y) = C |
  | aₙ y⁽ⁿ⁾ + … + a₀ y = r(x), rational aₖ | characteristic roots, and undetermined coefficients when r is polynomials, e^{ax}, cos bx, sin bx | explicit, including resonance |
  | anything else, with y, y', … given at one point | Dormand–Prince (adaptive Runge–Kutta) | numeric |
- **The answer:** an `OdeSolution`.
  - `form`: Explicit (`branches`), Implicit (`relation`) or Numeric (`trajectory`).
  - `constants`: the arbitrary constants C₁, C₂, … that are left.
  - `method`, `notes`, and `verified`, which says the answer was substituted back into the equation.
- **Conditions fix the constants,** including boundary conditions at two points for linear equations.
- **Numerical tools:** `numerics/ode.hpp` has the integrators themselves (`euler`, `rk4`, `dormand_prince`) for any system Y' = F(t, Y). `Ode::system()` turns an equation of order n into such a system.
- **Command line:** `./example_ode "y' = -2y; y(0) = 1"`, with `--to 20` to set where a numerical solution stops.

### Partial differential equations

`diffeq::solve_pde(text)` (`diffeq/pde_solve.hpp`) solves a PDE in two variables with its conditions:

```cpp
diffeq::solve_pde("u_t = 2*u_xx; u(x, 0) = sin(pi*x); u(0, t) = 0; u(1, t) = 0").toString();
// "u = exp(-(2 * pi ^ 2 * t)) * sin(pi * x)"
diffeq::solve_pde("u_t + 3*u_x = 0; u(x, 0) = exp(-x^2)").toString();   // "u = exp(-(x - 3 * t) ^ 2)"
diffeq::solve_pde("u_t + u*u_x = 0; u(x, 0) = -x; x in [-1, 1]").shock_time;   // 1: Burgers' shock forms at t = 1
```

- **Writing it:** derivatives are `u_t`, `u_xx`, `u_xt`, or `diff(u, x, x)`, or `\frac{\partial^{2} u}{\partial x^{2}}` in LaTeX.
  - **Conditions** fix one variable: `u(x, 0) = f(x)` (initial), `u(0, t) = 0` (Dirichlet), `u_x(1, t) = 0` (Neumann).
  - **Domain:** `x in [0, 1]` sets it, and `periodic in x` makes it periodic. Otherwise the domain is inferred from the conditions.
- **Classification:** `parse_pde(text).pde.classify()` gives the order, linearity, and type: elliptic, parabolic, hyperbolic, mixed (with where), transport or quasilinear.
- **Methods,** in order:

  | Problem | Method | Answer |
  |---|---|---|
  | a u_t + b u_x = c u + d; u_t + s(u) u_x = 0 | characteristics | exact; implicit with the shock time |
  | heat or wave on an interval with zero ends; Laplace on a rectangle with one nonzero side | separation of variables | exact for finite combinations of modes, else a series (closed-form or numerical coefficients) |
  | u_t = F(x, t, u, u_x, u_xx), linear | Crank–Nicolson | a grid |
  | u_t = F or u_tt = F, otherwise | method of lines with Dormand–Prince | a grid |
  | A u_xx + C u_yy = f on a rectangle | 5-point stencil, red–black SOR | a grid |
- **The answer:** a `PdeSolution` whose `form` is Exact, Implicit, Series or Grid. `evaluate({{"x", 0.3}, {"t", 0.1}})` gives u at a point whatever the form.
- **Command line:** `./example_pde "u_t = u_xx; u(x, 0) = sin(pi*x); u(0, t) = 0; u(1, t) = 0"`, with `--method lines|cn|exact`, `--points N` and `--to T`.

## 13. Steps, and one entry point for user interfaces

**Steps.** Pass a `core::StepLog` and the engine records its working as a tree of `core::Step { title, latex, detail, substeps }`:
- to `solve` through `SolveOptions::steps`;
- to `differentiate`, `antiderivative`, `limit` and `definite_integral` as their last argument.

Titles and details carry inline maths between `$` signs. `core::to_text` prints the tree as an outline, and on the command line `./example_solve --steps "x^2 - 5x + 6 = 0"` does the same.

```cpp
core::StepLog log;
solve::SolveOptions options;
options.steps = &log;
solve::solve("x^2 - 5x + 6 = 0", options);
log.steps()[0].title;   // "Use the quadratic formula"
```

**One entry point.** `api::run(operation, input, options)` (`api/api.hpp`) answers any of `solve`, `simplify`, `derivative`, `integral`, `limit`, `taylor`, `ode` or `factor` (the prime factorisation of an integer), with the steps. `run_json` does the same with strings, for the web front end. It never throws: errors come back in the response. If the text is always LaTeX, pass `{"syntax": "latex"}`: a short input such as `ax + b` has nothing that marks it as LaTeX.

```cpp
api::run("limit", "\\frac{\\sin x}{x}", api::parse_options("{\"point\": \"0\"}")).answer_latex;   // "1"
```

## 14. Extending

The vocabulary is data, so most extensions need no change to core:
- **A new operator:** build a `Signature` that `extend`s `Signature::standard()` and `add` the `Operator`. Copy an interpretation and `define` its meaning. To differentiate it, add a rule to a copy of `calculus::DerivativeRules::standard()`.
- **A new kind of value**, such as vectors: subclass `ValueObject` and give it a `Sort`, as `linalg/interpretation.hpp` does.
- **A new algebra to evaluate in:** write an `Interpretation<Carrier>`, as `finite_field_interpretation` does for F_p.
