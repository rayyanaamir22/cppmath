# core plan

_Last updated 2026-12-19 · status: **active** · roadmap items 1–10: 8 done, 2 in part_

`core` is the syntax layer of cppmath, and the centre of the symbolic engine. It holds immutable expression trees over a vocabulary of operators, a parser and printer for them, and pluggable interpretations that give a tree a value. Calculus, simplification, set expressions and algebraic evaluation are all *consumers* of it.

How it is built (layers, contracts, the standard vocabulary, design decisions): [docs/architecture/core.md](../../docs/architecture/core.md).

## Status

The original seven milestones are done: syntax metadata, terms, traversal and semantics, parser, sets, binders, a second carrier. So are `simplify` and the consumers in [calculus](../calculus/plan.md), [linalg](../linalg/plan.md), [abstract_algebra](../abstract_algebra/plan.md) and [category](../category/plan.md).

| Test target | Cases | Assertions | Covers |
|---|---|---|---|
| `test_signature` | 10 | 65 | sorts, lookups, operator shapes (incl. binders), variadics, `extend`, reserved words |
| `test_expression` | 10 | 51 | `Constant`/`Variable` invariants, builders, `Apply` validation, clone/equals/hash, `Function` |
| `test_traversal` | 10 | 25 | `fold`, `transform`, analysis, `Substitution` (simultaneous, sort-checked, `compose`) |
| `test_evaluate` | 8 | 37 | environments, real evaluation, domain errors, a second carrier (Z/7) |
| `test_binders` | 29 | 151 | `Bind`, free variables, α-equivalence, capture-avoiding substitution, `sum`/`prod`, parsing |
| `test_simplify` | 11 | 227 | identities, signs, exact folding, idempotence, value preservation |
| `test_setexpr` | 40 | 494 | `Value`, the sets/logic vocabulary, brackets, aliases, declared sorts, evaluation, round-trips with the `sets` library's text |
| `test_syntax` | 15 | 16146 | overloads, postfix, implicit products, identifiers, set-builder syntax, α-equality, pretty-printing; both printers round-trip on 4,000 random expressions |
| `test_semantics` | 15 | 254 | conditionals, integrals, quantifiers, closures, set-builder, exact rationals, simplification laws, combining like terms |
| `test_parser` | 17 | 118 | lexer, precedence, associativity, calls, variadics, error positions, round-trips |

Consumers with their own tests: `test_field_interpretation`, `test_diff`, `test_linear`, `test_category`. The set operations are tested in `test_normal_form`.

## Roadmap

How each finished item works is in the [architecture doc](../../docs/architecture/core.md).

- [x] **1. Overload resolution.** Several operators per symbol, chosen bottom-up by sort; `=` is checked when a tree is built.
- [x] **2. A linalg interpretation:** `linalg/interpretation.hpp` (vectors, matrices, `[[1, 2], [3, 4]]`), through `ValueObject`.
- [x] **3. More binders:** λ, ∀, ∃, ∫, set-builder.
- [x] **4. Conditionals:** `if`, lazy operators, short-circuiting `and`/`or`.
- [ ] **5. Number systems (in part).** Done: `Rational`, `evaluate_exact`, exact fractions in `simplify`. Complex numbers in part (#31): the imaginary unit `i`, `evaluate_complex`, and powers of i in `simplify`. Open: `Integer`/`Rational`/`Complex` as *sorts* (needs subsorting, so that an Integer is accepted where a Real is; `i` has sort Real for now), arbitrary precision (with [number_theory](../number_theory/plan.md)), and complex arithmetic inside `simplify` itself (`rectangular` does it on request: (1 + 2i)(3 − i) → 5 + 5i).
- [ ] **6. Sets vocabulary (in part).** Done: `\`, `subset`, `cardinality`. Open: Cartesian product, which needs sets of pairs ([sets](../sets/plan.md) items 5–6).
- [x] **7. Simplification:** `x/x`, logic and set identities, `combine_like_terms`, `pretty`. (`algebra::collect` also collects, through polynomials in one variable: see [algebra](../algebra/plan.md).)
- [x] **8. Equality and identity:** `equals` and `hash` ignore bound names. (No benchmark asks for hash-consing.)
- [x] **9. Parser polish:** implicit products, UTF-8 identifiers, `Notation::Postfix`.
- [x] **10. Category theory:** a first step, now in its own [plan](../category/plan.md).
- [ ] **11. Functions of other sorts** *(proposed)*: λ is Real → Real only; several parameters and other sorts need function sorts like `A -> B`. Includes `core::Function` with several parameters (moved from [calculus](../calculus/plan.md) item 1): its domain is a `sets::Set` of doubles, so it needs product sets too.
- [ ] **12. Symbolic integration:** `integral` is evaluated numerically; antiderivatives belong to [calculus](../calculus/plan.md) item 5.
- [x] **14. LaTeX syntax** (issue #17): `parse::LatexParser` and `latex()`, round-tripping; still open: `\forall`/`\exists`, `\lambda`, `\begin{cases}` as `if`. (Inverse functions: item 15.)
- [x] **15. Pattern matching and inverse trigonometry** for [identities](../identities/plan.md): `core/Match.hpp`; `asin acos atan` (`\arcsin`, `\sin^{-1}`), with exact values; `simplify` decides numeric comparisons and exact log ratios.
- [x] **16. Derivatives of unknown functions:** the `diff(y, x, ...)` operator (a multi-index, for ODEs and PDEs), `\frac{dy}{dx}` and `\partial` in LaTeX, primes in identifiers (`y'`), for [diffeq](../diffeq/plan.md). Also `sinh`, `cosh` (separation of variables) and `0 / x → 0` in `simplify`.
- [x] **17. Exact values of the forward trigonometric functions** in `simplify`, for [calculus](../calculus/plan.md)' Taylor coefficients and limits: `sin`, `cos`, `tan` at the multiples of π/6 and π/4 (`cos(2*pi/3) → -(1 / 2)`), and `sqrt` of rational perfect squares (`sqrt(9/4) → 3 / 2`).
- [ ] **18. Cancel common factors in `simplify`:** `x \cdot \frac{1}{x}`, `\frac{2x}{2\sqrt{u}}`, `\frac{\frac{1}{x}}{x}`, `(x^{2})^{2}`. Derivatives and the standard form of ODEs show them uncancelled. The integrator and the limits have their own versions (`Product` in `integrate.cpp`, `cancel` in `limit.cpp`) that could move here.
- [ ] **19. More exact simplification:** `\sqrt{8} = 2\sqrt{2}`, `\sin^{2} x + \cos^{2} x = 1`, `5! = 120`, and finite sums (`\sum_{i=1}^{3} i = 6`).
- [ ] **20. Real odd roots:** `\sqrt[3]{-8}` is -2, but is read as the power `(-8)^{1/3}`, which is undefined for a negative base, so `\sqrt[3]{x} = -2` finds no solution. Needs an n-th root operator.
- [ ] **21. LaTeX for calculus inside larger expressions:** `\frac{d}{dx}(\dots)`, `\int \dots dx` without bounds and `\lim` are refused or misread unless they are the whole input (the UI splits them off). And `\lambda` can't be a variable, because it spells the binder in the plain syntax.
- [ ] **13. Set equality** *(proposed)*: `=` on sets is structural, so `{1} = [1, 1]` is false. `sets::equivalent` could now decide it properly.

## Performance

- Vectorised evaluation of one expression over many inputs (compile the tree to a flat instruction list, then evaluate lanes with SIMD), shared with [numerics](../numerics/plan.md). Scalar `evaluate` is the baseline; add a benchmark under `benchmarks/core/`.
- No hash-consing, tree sharing or expression templates until a benchmark shows they are needed.

## Connections

- **Offers:** the AST, parser, printer and interpretations to [calculus](../calculus/plan.md), [sets](../sets/plan.md) (set text), [abstract_algebra](../abstract_algebra/plan.md) (F_p and other carriers), [linalg](../linalg/plan.md) (vectors and matrices), [category](../category/plan.md) (terms as arrows), [algebra](../algebra/plan.md) (polynomials ↔ expressions) and [numerics](../numerics/plan.md) (root finding on expressions).
- **Needs:** `sets` (the only module core depends on), `utils::format_number`.
- **Dependency rule:** other modules depend on core, never the reverse (except `sets`).

## Open questions

- **Choices made that can be revisited** (reasons in the [architecture doc](../../docs/architecture/core.md)): bottom-up overloads without inference, `[[` for matrices and `vec(...)` for vectors, quantifiers refused over infinite sets, implicit products that need adjacency.
- Exact numerics: how Integer and Rational sorts should relate to Real.
- Whether `Sort` should eventually *be* a `sets::Set` (dependent typing like `x : [0, 1)`) or stay a pure tag.
