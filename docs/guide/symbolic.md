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
- **Functions and constants:** `sin cos tan exp log sqrt abs`, `n!`; `pi`, `e`, `inf`.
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
| `evaluate_value(expr, env)` | `Value`: real, bool, set, function | `ValueInterpretation.hpp` |
| `linalg::evaluate_linear(expr)` | `Value` with vectors and matrices | `linalg/interpretation.hpp` |
| `evaluate(expr, finite_field_interpretation(field), env)` | F_p | `abstract_algebra/field/FieldInterpretation.hpp` |

```cpp
Environment<double> env;
env.bind("x", 3);
evaluate_real(*e, env);                                     // 10
evaluate_exact(*parser.parse("1/3 + 1/6")).toString();      // "1/2"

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
- **Errors:** a bad domain (`1/0`, `log(-1)`) throws `std::invalid_argument`. An unbound variable, or an operator the interpretation doesn't define, throws `std::out_of_range`.

## 5. Simplifying

`simplify(expr)` (`Simplify.hpp`) applies identities and exact arithmetic, and keeps irrational values symbolic. `combine_like_terms` also collects terms and factors.

```cpp
pretty(*simplify(*parser.parse("0*y + x*1 + 2/4")));               // "x + 1 / 2"
pretty(*combine_like_terms(*parser.parse("x + 2*x*y + x - y*x")));   // "2 * x + x * y"
```

Both treat identities as always valid, so `0 * log(0)` becomes `0`. The result equals the input wherever the input is defined.

## 6. Substituting

A `Substitution` (`Substitution.hpp`) replaces variables, all at once. It never lets a binder capture a variable: it renames the bound one instead.

```cpp
Substitution sub;
sub.bind("x", *parser.parse("t + 1"));
pretty(*sub.apply(*e));   // "2 * (t + 1) ^ 2 - 3 * (t + 1) + 1"
```

## 7. Differentiating

`calculus::differentiate(expr, var)` (`calculus/diff.hpp`) returns the derivative, already simplified. It handles the chain rule, `sum`, `integral` (by Leibniz's rule) and `if`.

```cpp
pretty(*calculus::differentiate(*parser.parse("x^3 * sin(x)"), "x"));   // "3 * x ^ 2 * sin(x) + x ^ 3 * cos(x)"
```

## 8. Polynomials

`algebra/expression.hpp` turns expressions in one variable into `Polynomial`s, and back.

```cpp
auto p = algebra::from_expression(*parser.parse("(x - 1)*(x + 2)"), "x");   // double coefficients
p.toString();                                                             // "(((x ^ 2) + x) - 2)"
algebra::real_roots(p);                                                   // {-2, 1}
pretty(*algebra::collect(*parser.parse("a*x + b*x + x^2"), "x"));        // "x ^ 2 + (a + b) * x"
```

- **Exact coefficients:** `algebra::to_rational_polynomial` keeps them exact (`BigRational`).
- **Factoring:** `algebra::factor_rational` factors over ℚ; `factor_rational` of x⁴ − 1 has 3 irreducible factors.
- **Roots:** `algebra/roots.hpp` gives complex roots and multiplicities.

## 9. Solving

`solve::solve(text)` (`solve/solve.hpp`) is the entry point. It takes one equation, or several separated by `;` or new lines, and picks a method by the equations' shape.

```cpp
solve::solve("x^2 - x - 1 = 0").toString();      // "x = (1 - sqrt(5)) / 2 or x = (1 + sqrt(5)) / 2"
solve::solve("2x + y = 1; x - y = 2").toString(); // "x = 1, y = -1"
```

| Shape | Method | Answer |
|---|---|---|
| linear in the unknowns, any number of equations | Gaussian elimination over ℚ | exact: a point, none, all, or a family with free variables |
| one polynomial equation, rational coefficients | factoring over ℚ | exact for linear and quadratic factors; numeric for higher degrees |
| one polynomial equation, other real coefficients | polynomial root finding | numeric |
| anything else in one unknown | sign changes on [−100, 100], refined by Brent's method | numeric, possibly incomplete |

The returned `SolutionSet` holds:
- `kind`: `None`, `Finite`, `All` or `Parametric`;
- `points`: each variable's value as an exact `Expression` (when there is one), its `numeric` value, and its `multiplicity`;
- `method`: how the answer was found;
- `notes`: caveats, such as complex roots left out or a numerical search that can miss roots.

`SolveOptions` names the unknowns and sets the numerical search interval.

**Not supported yet** (each throws `std::invalid_argument`): inequalities, nonlinear systems, and symbolic parameters (`a*x = 1` solved for x).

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
| `\left| x \right|`, `n!`, `\pi`, `\infty` | abs(x), factorial, the constants |
| `\le \ne \in \cup \cap \setminus \land \lor \lnot`, `\{1, 2\}`, `[0, 1)` | relations, logic and sets |
| `\sum_{i=1}^{n} i^2`, `\int_{0}^{1} t^2 \, dt` | binders: the sum's body runs to the next + or -; the integral's ends at `dt` |
| `\theta`, `x_1`, `v_{max}`, `\operatorname{rate}` | the names θ, x₁, v_max, rate |
| `\operatorname{if}(c, a, b)` | any operator without a LaTeX form of its own |

- **Choosing a syntax:** `solve(text)` and `solve::parse_equations` pick a reader by themselves. Text with a backslash command or a braced script (`^{`, `_{`) is LaTeX; anything else is plain. `SolveOptions::syntax` forces one.
- **Separating equations:** in LaTeX, `\\` separates equations as `;` does. `$…$` delimiters, `\begin{aligned}` environments and `&` are ignored.
- **Output:** `SolutionSet::toLatex()` and `Equation::toLatex()` write LaTeX, and `example_solve` answers LaTeX input in LaTeX, or any input with `--latex`.
- **Not read yet:** `\forall`, `\lambda` and `\begin{cases}` (which can be written `\operatorname{forall}(x, A, P)` and so on), and inverse functions such as `\sin^{-1}`.

## 11. Extending

The vocabulary is data, so most extensions need no change to core:
- **A new operator:** build a `Signature` that `extend`s `Signature::standard()` and `add` the `Operator`. Copy an interpretation and `define` its meaning. To differentiate it, add a rule to a copy of `calculus::DerivativeRules::standard()`.
- **A new kind of value**, such as vectors: subclass `ValueObject` and give it a `Sort`, as `linalg/interpretation.hpp` does.
- **A new algebra to evaluate in:** write an `Interpretation<Carrier>`, as `finite_field_interpretation` does for F_p.
