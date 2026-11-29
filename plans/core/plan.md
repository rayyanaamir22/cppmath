# core plan

_Last updated 2026-11-29 · status: **active** · all 7 original milestones done; 8 of 10 roadmap items done, 2 in part_

`core` is the syntax layer of cppmath, and the centre of the symbolic engine. It holds immutable expression trees over a vocabulary of operators, a parser and printer for them, and pluggable interpretations that give a tree a value. Calculus, simplification, set expressions and algebraic evaluation are all *consumers* of it.

How it is built (layers, contracts, the standard vocabulary, design decisions): [docs/architecture/core.md](../../docs/architecture/core.md).

## Status

| # | Milestone | State |
|---|---|---|
| 1 | Syntax metadata: `Sort`, `Operator`, `Signature`, `standard()` | done |
| 2 | Generic terms: `Expression`, `Constant`, `Variable`, `Apply`, builders | done |
| 3 | Traversal + semantics: `fold`, `transform`, `Substitution`, `Interpretation`, `Environment`, `evaluate`, `Function` | done |
| 4 | Parser: `Lexer`, Pratt `Parser`, `ParseError`, canonical printer, round-trip tests | done |
| 5 | Sets through core: relations, logic, set operators, interval/set literals, the multi-sorted `Value` | done |
| 6 | Binders: `Bind`, scoped evaluation, capture-avoiding substitution, `sum`/`prod` | done |
| 7 | Second carrier: F_p interpretation, `examples/core_demo.cpp` | done |
| + | `core::simplify`; `calculus::differentiate` (in [calculus](../calculus/plan.md)) | done |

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

Consumers with their own tests: `test_field_interpretation` (10 cases, [abstract_algebra](../abstract_algebra/plan.md)) and `test_diff` (11 cases, [calculus](../calculus/plan.md)).

## Roadmap

How each finished item works is in the [architecture doc](../../docs/architecture/core.md).

- [x] **1. Overload resolution.** Several operators per symbol, chosen bottom-up by sort; `=` is checked when a tree is built.
- [x] **2. A linalg interpretation:** `linalg/interpretation.hpp` (vectors, matrices, `[[1, 2], [3, 4]]`), through `ValueObject`.
- [x] **3. More binders:** λ, ∀, ∃, ∫, set-builder.
- [x] **4. Conditionals:** `if`, lazy operators, short-circuiting `and`/`or`.
- [ ] **5. Number systems (in part).** Done: `Rational`, `evaluate_exact`, exact fractions in `simplify`. Open: `Integer`/`Rational` as *sorts* (needs subsorting, so that an Integer is accepted where a Real is), arbitrary precision (with [number_theory](../number_theory/plan.md)), complex numbers.
- [ ] **6. Sets vocabulary (in part).** Done: `\`, `subset`, `cardinality`. Open: Cartesian product, which needs sets of pairs ([sets](../sets/plan.md) items 5–6).
- [x] **7. Simplification:** `x/x`, logic and set identities, `combine_like_terms`, `pretty`.
- [x] **8. Equality and identity:** `equals` and `hash` ignore bound names. (No benchmark asks for hash-consing.)
- [x] **9. Parser polish:** implicit products, UTF-8 identifiers, `Notation::Postfix`.
- [x] **10. Category theory:** a first step, now in its own [plan](../category/plan.md).
- [ ] **11. Functions of other sorts** *(proposed)*: λ is Real → Real only; several parameters and other sorts need function sorts like `A -> B`.
- [ ] **12. Symbolic integration:** `integral` is evaluated numerically; antiderivatives belong to [calculus](../calculus/plan.md) item 5.
- [ ] **13. Set equality** *(proposed)*: `=` on sets is structural, so `{1} = [1, 1]` is false. `sets::equivalent` could now decide it properly.

## Performance

- Vectorised evaluation of one expression over many inputs (compile the tree to a flat instruction list, then evaluate lanes with SIMD), shared with [numerics](../numerics/plan.md). Scalar `evaluate` is the baseline; add a benchmark under `benchmarks/core/`.
- No hash-consing, tree sharing or expression templates until a benchmark shows they are needed.

## Connections

- **Offers:** the AST, parser, printer and interpretations to [calculus](../calculus/plan.md), [sets](../sets/plan.md) (set text), [abstract_algebra](../abstract_algebra/plan.md) (F_p and other carriers), [algebra](../algebra/plan.md) (polynomials ↔ expressions) and [numerics](../numerics/plan.md) (root finding on expressions).
- **Needs:** `sets` (the only module core depends on), `utils::format_number`.
- **Dependency rule:** other modules depend on core, never the reverse (except `sets`).

## Decisions made (revisit if wrong)

- **Overloads:** resolved bottom-up from argument sorts, with no inference; overloads of a symbol share precedence. `Any` stays as a wildcard that loses to an exact match.
- **`Value`:** open, through `ValueObject`, so core never learns about vectors.
- **Literals:** `[[` always opens a list of lists; vectors are `vec(...)`, because `[1, 2]` is an interval.
- **∀/∃ over infinite sets:** refused. Set-builder over an infinite set is allowed, as a lazily tested set.
- **Implicit products** need adjacency (`2x`, not `2 x`) and bind like `*`, so `1/2x` is `(1/2)*x`.

## Open questions

- Exact numerics: how Integer and Rational sorts should relate to Real.
- Whether `Sort` should eventually *be* a `sets::Set` (dependent typing like `x : [0, 1)`) or stay a pure tag.
