# Solve Architecture

What to do next: [plans/solve/plan.md](../../plans/solve/plan.md). How to use it: [docs/guide/symbolic.md](../guide/symbolic.md).

## Flow

```
text --parse_equations--> Equation (lhs, rhs) ... --difference--> f = simplify(lhs - rhs)
f ... --classify--> linear system | polynomial over Q | rational | identities | one square root | real polynomial | other --> SolutionSet
```

- **Unknowns and parameters:** the unknowns are `SolveOptions::variables`, or every symbol. The exception is a single nonlinear equation with several symbols, which is solved for the one of `x y z t` it contains.
- **Parameters:** the other symbols are parameters. They are allowed only in one equation in one unknown, and only the identities handle them (see [Identities](#identities)); a numerical search could not evaluate them.

## Dispatch, in order

1. **Linear:** `algebra::linear_coefficients` succeeds on every equation, so the coefficients are exact rationals. This covers identities and contradictions too, and any number of equations.
   - The augmented matrix is reduced to reduced row echelon form over `BigRational`. Every pivot is exact, so any nonzero one will do.
   - A row 0 = c with c ≠ 0 means `None`. Full rank means one `Finite` point. Lower rank means `Parametric`, with the non-pivot unknowns free.
2. **One equation, one unknown, polynomial over ℚ** (`algebra::to_rational_polynomial`):
   - **a quadratic with a linear term** goes straight to the quadratic formula, whether or not it factors (see [The quadratic formula](#the-quadratic-formula));
   - **only the powers 0, k and 2k** (k > 1, as in u⁶ − 3u³ + 2): a quadratic in xᵏ, solved by substituting t = xᵏ. That finds exact roots that factoring can miss: x⁴ − 4x² + 1 is irreducible over ℚ, but x = ±√(2 ± √3).
   - **otherwise** `algebra::factor_rational`, then factor by factor:
   - **linear factors:** rational roots;
   - **quadratic factors:** the quadratic formula. A negative discriminant gives two non-real roots, kept in `SolutionSet::complex`.
   - **pure powers** a xⁿ + c: ±|c/a|^(1/n), exactly;
   - **any other factor of degree ≥ 3:** `algebra::real_roots` on that factor, which has no repeated roots, so its numeric roots are reliable; they are marked numeric. Its non-real roots come from `algebra::complex_roots`.

   Since the factorisation is complete, an empty answer is a proof: `None`. The non-real roots complete the count (see [Non-real roots](#non-real-roots-the-fundamental-theorem-of-algebra)).
3. **Rational equation over ℚ** (`algebra::to_rational_function`): the reduced numerator is solved as in step 2.
4. **The quadratic formula, then identities** (see below): `e^{2x} - 3e^{x} + 2 = 0`, `2^x = 8`, `sin(x) = 1/2`, `|2x - 1| = 3`. They come after the exact polynomial methods, which find every root, and before the numeric ones.
5. **One square root** (`radical_equation`): f = A(x) + B(x)√g(x) with A, B, g polynomials over ℚ, as in √x = x − 2.
   - **The form** is recognised by putting numbers in for √g: f must be linear in it.
   - **Squaring** B√g = −A gives A² − B²g = 0, solved as in step 2. Its roots are those of A + B√g and of A − B√g, so every solution is among them, and each candidate is substituted back to drop the false ones.
   - **If A² = B²g identically,** as for √(x²) = x, the answer is the condition −A ≥ 0.
6. **Polynomial with real coefficients** (`algebra::from_expression`): `real_roots_with_multiplicity`, numeric.
7. **Anything else in one unknown:** `numerics::find_roots`.
   - It samples for sign changes in the search interval, skipping points where f is undefined, then refines each with Brent's method.
   - It drops sign changes at poles: there |f| stays large instead of reaching rounding level.
   - The kind is `Finite` even when nothing is found, since a search proves nothing.
8. **Otherwise** (nonlinear systems, or one nonlinear equation in several unknowns): `std::invalid_argument`.

## Identities

`solve/identities.hpp` holds a rule book of 31 identities, written in LaTeX in `src/solve/rules.cpp`. Each is a pattern equation (`a^{u} = b`), axes for the parameters its cases depend on, and the cases themselves: a condition and an `Outcome` (`solve` equations further, `all`, `none`, `where` a condition, or `unhandled`).

- **Slots:** the matcher (`core/Match.hpp`) binds pattern variables to subtrees.
  - `u` and `v` must contain the unknown, and every other letter must be free of it, which also decides argument order for `+` and `*`.
  - `n` must be a positive integer literal, and `k` in an outcome is a new integer: renamed if taken, and listed in `SolutionSet::integers`.
- **Case tables:** each parameter has an axis.
  - A real axis has integer breakpoints: {−1, 0, 1} gives 7 cells, the points and the open intervals between them. A parity axis has two cells, even and odd.
  - When an identity is compiled (once, in a function-local static), every case's condition is evaluated at samples of every cell of the product of the axes: the point, or three points of an interval. The compile fails unless exactly one case holds throughout each cell.
  - So the table stores the case for each cell, like a Cayley table, and the cases are known to be exhaustive and disjoint over the cells. `test_identities` also solves a concrete equation in every cell and checks the answers by substituting them back. `bench_identities` compares the lookup with evaluating the conditions: about 60× faster.
- **Lookup:**
  - A parameter whose value is a number is located among the breakpoints, exactly through `algebra::exact_value` when it is rational and as a double otherwise. That gives one cell, and one case.
  - A symbolic parameter can be in any cell its assumptions allow, so several cases may apply. Their conditions, with the bindings substituted, label the branches of `Kind::Cases`.
- **Index:** rules are bucketed by the operator at the head of their left side, and tried in order within a bucket. Specific patterns come first (`a^{u} = 1` before `a^{u} = b`), and the isolation moves (`u + c = b`, `c u = b`, …) come last.
- **Driver:**
  - `by_identities` orients the equation so the unknown is on the left; if it is on both sides, it also tries `lhs − rhs = 0`. Then it matches, applies the case, and solves each resulting equation with `solve_for`.
  - `solve_for` stops when the unknown stands alone. Otherwise it uses the full dispatch when there are no parameters left, so `x^2 + 1 = 5` still factors over ℚ, and the identities when there are. Recursion is limited to depth 40.
- **Combining answers:** alternatives (`u = b ∨ u = −b`) are united (`unite`). Cases distribute over the alternatives, and an answer that is a condition is joined with `or`.
- **Writing the answer:**
  - Families are written c₀ + c₁·k, since they are linear in their integers: the coefficients come from substituting 0 and 1, and the form is checked at k = 2.
  - Constants take the shorter of `simplify`'s form and `combine_like_terms`', with fractions written on top (5π/6).
- **Domains:** a root at which the equation as written can't be evaluated (`log` of a negative) is dropped with a note, as poles are.

The conventions are those of `simplify` and `std::pow`: 0⁰ = 1, and a negative base takes integer exponents only.

## The quadratic formula

`by_quadratic` runs first in `by_identities`, so at every depth, with or without parameters.
- **Recognising a g² + b g + c = 0:** `find_quadratic` tries candidates for g in order:
  - xᵏ, where k is the gcd of the exponents of x;
  - x itself;
  - each function of x in the equation (sin x, eˣ, 2ˣ, ln x).

  Each candidate is replaced by a new letter t (`in_terms_of`, which also turns x⁶ into t² when g = x³), and `algebra::polynomial_coefficients` must then give a polynomial of degree 2 in t with no x left. Before that, `split_powers` writes e^{2x} as (eˣ)², a^{2x} as (aˣ)², and 4ˣ as (2ˣ)², so the powers show.
- **What it skips:**
  - b = 0 (a pure square, which `u^{2} = b` answers as ±√b);
  - a product equal to 0, which `u v = 0` splits into its factors directly;
  - square roots, left to the radical method, which writes x = (3 + √5)/2 where t = √x would give ((1 + √5)/2)².
- **Rational coefficients:** scaled to coprime integers, then the exact formula (`quadratic_formula`), the same code that polynomial factors use. The discriminant's sign decides: two roots (rational when it is a perfect square, else k√d over 2a with the gcd cancelled), one double root, or two non-real roots.
- **Other coefficients:**
  - **numbers** (x² − πx + 1): the sign of the discriminant is decided numerically, and there is one case;
  - **symbols:** one case per sign of b² − 4ac, each with a ≠ 0 when a is symbolic, and a case a = 0 that solves b g + c = 0 instead. A case that can't be solved is noted, as in `apply_identity`, and nested cases join their conditions with ∧ (`add_case`).
- **Substituting back:** for g ≠ x, each root r becomes the equation g = r, solved by `solve_for`: e^x = 2 by the identities, u³ = 1/3 by the polynomial methods, sin x = 1 as a periodic family. A root outside g's range (eˣ = −3) has no solution.

## Non-real roots: the fundamental theorem of algebra

The solver works over ℝ, but a polynomial of degree n has n complex roots counted with multiplicity, so the ones that aren't real are reported rather than dropped.
- **Where they go:** `SolutionSet::complex`, a list of `ComplexValue` (re ± im·i, exact when they come from the quadratic formula, numeric from `algebra::complex_roots` otherwise). They aren't points, so `toString` and `kind` are unchanged: x² + 4 = 0 has no solution, and its complex roots are x = ±2i.
- **Counting them:** for degree 3 and up, a last step ("Count the roots") says how many of the n roots are real and how many are not.
- **Combining answers:** `unite` merges the lists of both sides, so after a substitution (u³ = 1/3 or u³ = 1/2) every non-real root of the original polynomial is there.
- **Printing:** `complexToString` and `complexToLatex`; the API returns the LaTeX as `complex_latex`.

**Over ℂ** (`SolveOptions::domain = Domain::Complex`), `include_complex` turns the list into solutions at the very end, after the real roots.
- **Why last:** `drop_poles` and `drop_undefined` evaluate over ℝ, where a complex value would look undefined and be dropped.
- **The value:** `ComplexValue::value()` writes it re ± im·i with the real part first (`1 - 2 * i`, `-2 * i`), using core's atom `i`. Its parts are in `numeric` and `imaginary`.
- **Symbolic quadratics:** the negative-discriminant case gives (−b ± i√(4ac − b²))/(2a) instead of no solution.
- **Substitutions:** a substituted quadratic whose t-roots would be complex (x⁴ + x² + 1) is factored instead, so its roots aren't lost. A repeated t-root repeats the solutions it leads to.
- **Other equations** (eˣ = −1) are still solved over ℝ, with a note: complex logarithms and inverse functions are not in the identities yet.

## Poles

After any one-variable method, roots where a divisor of the equation **as written** is 0 are dropped, with a note. The divisors are collected from lhs and rhs before `simplify` runs, because `simplify` may cancel them (x/x → 1). An identity gets the note "except where a denominator is 0".

## Syntax

`parse_equations` reads LaTeX (`core::parse::LatexParser`) or plain text, chosen by `looks_like_latex` unless `Syntax` forces one. In LaTeX, `\\` also separates statements. `\begin{…}`/`\end{…}` and `&` are blanked with spaces rather than removed, so error positions still point into the original text.

## Representing answers

- **Exact values** are core expressions, so they print with `pretty`, evaluate with `evaluate_real`, and substitute back with `Substitution`. `test_solve` does exactly that for every answer, and checks that rational answers give exactly 0.
- **Integers beyond 2⁵³**, which a `double` constant can't hold, are written in base 10¹⁵: `d₁ * 10^15 + d₀`.
- **Every value also carries `numeric`,** so callers that only want numbers don't need to evaluate.
- **Families and cases:** a periodic family has its integer (`k`) in `integers`, and `numeric` holds its member at k = 0. An answer that depends on parameters is `Kind::Cases`, a list of `Branch`es; an answer left as an inequality (`x > 0` for `0^x = 0`) is `Kind::Condition`.
- **`method` and `notes` say how the answer was found,** and what it may be missing. The aim is that a user never mistakes a numerical search for a proof.
