# Solve Architecture

What to do next: [plans/solve/plan.md](../../plans/solve/plan.md). How to use it: [docs/guide/symbolic.md](../guide/symbolic.md).

## Flow

```
text --parse_equations--> Equation (lhs, rhs) ... --difference--> f = simplify(lhs - rhs)
f ... --classify--> linear system | polynomial over Q | real polynomial | other --> SolutionSet
```

Every symbol must be an unknown: a symbol that isn't (a parameter) is rejected early, rather than turning into a numerical search that can't evaluate it.

## Dispatch, in order

1. **Linear:** `algebra::linear_coefficients` succeeds on every equation, so the coefficients are exact rationals. This covers identities and contradictions too, and any number of equations.
   - The augmented matrix is reduced to reduced row echelon form over `BigRational`. Every pivot is exact, so any nonzero one will do.
   - A row 0 = c with c ≠ 0 means `None`. Full rank means one `Finite` point. Lower rank means `Parametric`, with the non-pivot unknowns free.
2. **One equation, one unknown, polynomial over ℚ** (`algebra::to_rational_polynomial`): `algebra::factor_rational`, then root by root:
   - **linear factors:** rational roots;
   - **quadratic factors:** (−b ± k√d) / (2a), with the square part k² taken out of the discriminant by trial division and the gcd cancelled. A negative discriminant becomes a note about complex roots.
   - **degree ≥ 3:** `algebra::real_roots` on that factor, which has no repeated roots, so its numeric roots are reliable; they are marked numeric.

   Since the factorisation is complete, an empty answer is a proof: `None`.
3. **Rational equation over ℚ** (`algebra::to_rational_function`): the reduced numerator is solved as in step 2.
4. **Polynomial with real coefficients** (`algebra::from_expression`): `real_roots_with_multiplicity`, numeric.
5. **Anything else in one unknown:** `numerics::find_roots`.
   - It samples for sign changes in the search interval, skipping points where f is undefined, then refines each with Brent's method.
   - It drops sign changes at poles: there |f| stays large instead of reaching rounding level.
   - The kind is `Finite` even when nothing is found, since a search proves nothing.
6. **Otherwise** (nonlinear systems, or one nonlinear equation in several unknowns): `std::invalid_argument`.

## Poles

After any one-variable method, roots where a divisor of the equation **as written** is 0 are dropped, with a note. The divisors are collected from lhs and rhs before `simplify` runs, because `simplify` may cancel them (x/x → 1). An identity gets the note "except where a denominator is 0".

## Syntax

`parse_equations` reads LaTeX (`core::parse::LatexParser`) or plain text, chosen by `looks_like_latex` unless `Syntax` forces one. In LaTeX, `\\` also separates statements. `\begin{…}`/`\end{…}` and `&` are blanked with spaces rather than removed, so error positions still point into the original text.

## Representing answers

- **Exact values** are core expressions, so they print with `pretty`, evaluate with `evaluate_real`, and substitute back with `Substitution`. `test_solve` does exactly that for every answer, and checks that rational answers give exactly 0.
- **Integers beyond 2⁵³**, which a `double` constant can't hold, are written in base 10¹⁵: `d₁ * 10^15 + d₀`.
- **Every value also carries `numeric`,** so callers that only want numbers don't need to evaluate.
- **`method` and `notes` say how the answer was found,** and what it may be missing. The aim is that a user never mistakes a numerical search for a proof.
