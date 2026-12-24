# api: architecture

How answers with their working are produced and handed to a user interface. What to do next is in [plans/api/plan.md](../../plans/api/plan.md).

## Steps (`core/Steps.hpp`)

A worked answer is a tree of `core::Step { title, latex, detail, substeps }`:
- **`title`** says what was done ("Factor", "Apply L'Hôpital's rule").
- **`latex`** is the result of the step.
- **`detail`** says why or how.
- **`substeps`** are finer steps, shown collapsed in a GUI.

Titles and details are plain text with inline maths between `$` signs, the convention of KaTeX's auto-render.

`core::StepLog` records the tree:
- **`add`** appends a step; **`open` / `close`** (or the scoped `StepLog::Group`) nest the steps that follow under one.
- **`checkpoint` / `rollback`** undo an abandoned attempt. Solvers try methods and back out: the solver's identities fail over to numerical search, the integrator tries several substitutions, and the limit engine tries both quotients of a 0 · ∞ form. A failed attempt must leave no steps behind.
- **Recording is opt-in.** Every instrumented function takes a `StepLog*` that defaults to null, so existing callers and their output are unchanged, and the cost is one pointer test per step when nobody is listening.
- **`step_latex`** prints a step with `core::latex`, minus the brackets the printer keeps around a negated product for round-tripping: `-2x`, not `-\left(2x\right)`.

## What records what

| Engine part | Steps |
|---|---|
| `solve::solve` (`SolveOptions::steps`) | standard form; factor over ℚ and set each factor to zero; the quadratic formula and discriminant; restrictions and clearing denominators; elimination on the system; each identity from the rule book (titled by its name, with its explanation); simplifying an isolated value; discarding poles and undefined points; the numerical search |
| `calculus::differentiate` | one step per node that depends on the variable, titled by its rule (sum, product, quotient, power, chain), with the formula as detail and `d/dx(part) = result`; a sum is one step, not one per `+` |
| `calculus::antiderivative` | term by term, constant out, a standard integral, partial fractions, a substitution (and substituting back), by parts with u and dv, then the final form + C |
| `calculus::limit` | each rewrite of an indeterminate form (0 · ∞ as a quotient, ∞ − ∞ as one fraction, a power as an exponential), each use of the standard limit (1 + a/u)^u → e^a, each application of L'Hôpital's rule with the quotient it gives, then the evaluation; or the numerical estimate; for a two-sided limit, the check that both sides agree |
| `diffeq::solve_ode` (`OdeOptions::steps`) | per method: the standard form and integrating factor; the separated variables; the potential of an exact equation; the characteristic equation with its roots' steps nested, and the particular solution; then the constants and the check |
| `calculus::definite_integral` | the antiderivative's steps nested, F(b) − F(a) (limits at improper bounds), the value, and the numerical check |

Two notes on the instrumentation:
- **The integrator** threads its log through five mutually recursive strategies by a scoped, thread-local pointer, set by `antiderivative` for the length of the call, instead of a parameter on each.
- **The rule book's identities** (`src/solve/rules.cpp`) each carry an `explanation`, which becomes the step's detail ("Take the logarithm of both sides").

## The entry point (`api/api.hpp`)

`api::run(operation, input, options)` returns a `Response`:

```
{ "ok": true,
  "input_latex": "x^{2} - 5x + 6 = 0",
  "answer_latex": "x = 2 \\quad\\text{or}\\quad x = 3",
  "complex_latex": "",
  "method": "exact: the quadratic formula",
  "notes": [],
  "steps": [ { "title": "Use the quadratic formula", "latex": "…", "detail": "with $a = 1$, $b = -5$, $c = 6$", "substeps": [] }, … ],
  "error": "" }
```

- **Operations:** `solve`, `simplify`, `derivative`, `integral` (definite when given bounds), `limit`, `taylor`, `ode` and `factor` (an integer's prime factorisation, with a step per prime).
- **Input:** plain text or LaTeX. The `syntax` option says which. Without it `looks_like_latex` decides, and takes text with no command or braced script for plain: there `ax + b` has one variable called `ax`, so a front end that sends LaTeX should set `"syntax": "latex"`.
- **Options:** a flat JSON object (`var`, `point`, `side`, `lower`, `upper`, `order`, `assumptions`, `syntax`, `domain`). `"domain": "complex"` makes `solve` list every root of a polynomial equation, complex ones after the real ones.
- **Non-real roots:** for a polynomial equation, `complex_latex` lists its non-real roots (`x = -2i \quad\text{or}\quad x = 2i` for x² + 4 = 0), empty if there are none. They aren't solutions over ℝ, so `answer_latex` stays "no solution"; a UI can show them underneath.
- **Long numerical answers** (a search of sin x = cos x finds 64 roots) are cut to the 12 nearest 0, with a note.
- **No exceptions:** `run` catches every error and reports it in `error`, so a UI never has to unwind C++ exceptions across the WebAssembly boundary.
- **`run_json`:** strings in, JSON out. It is the one function the WebAssembly build exposes.
- **JSON by hand** (`src/api/json.cpp`): a writer and a reader for flat objects, so the library has no dependency besides doctest.

## The UI

The web front end lives in its own repository, `cppmath-ui`, with cppmath as a submodule compiled to WebAssembly by Emscripten. It renders `answer_latex` and the steps with KaTeX, and takes input from a MathLive math field with keyboard tabs. Its plan is in that repository.
