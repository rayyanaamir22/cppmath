# Core (symbolic expressions) Architecture

`core` is the syntax layer of cppmath: immutable term trees, a vocabulary of operators, a parser and printers, and pluggable *interpretations* that give a tree a value. This file covers the design; the API is documented in the headers (`include/cppmath/core/`), and what to do next is in [plans/core/plan.md](../../plans/core/plan.md).

**Design rule: separate syntax from semantics.** Sorts, operators, terms, the parser and the printers know only shapes. Interpretations and environments map shapes into a carrier type. Nothing in the term layer knows what `+` or `sin` means, so calculus, linear algebra and finite fields are all consumers. Modules depend on core; core depends only on `sets` and `utils`.

## Overview

```mermaid
classDiagram
    class Sort { name }
    class Operator { name, symbol, arity, sorts, notation, precedence }
    class Signature { add() resolve() standard() }
    class Expression { <<abstract>> sort() clone() equals() hash() accept() }
    class Constant { value }
    class Variable { name, sort }
    class Apply { op, args }
    class Bind { op, variable, operands }
    class Interpretation~Carrier~ { define() define_binder() define_lazy() define_closure() }
    class Environment~Carrier~ { bind() lookup() }
    class Substitution { bind() apply() }
    class Value { Real | Bool | Set | ValueObject }

    Signature "1" o-- "*" Operator
    Operator --> Sort
    Expression <|-- Constant
    Expression <|-- Variable
    Expression <|-- Apply
    Expression <|-- Bind
    Apply --> Operator : non-owning
    Bind --> Operator : non-owning
    Apply "1" *-- "*" Expression : args
    Bind "1" *-- "1..*" Expression : operands
    Parser --> Signature
    Parser --> Lexer
    Parser ..> Expression : produces
    Substitution ..> Expression : rewrites
    Interpretation ..> Operator : keyed by name
    Interpretation ..> Value : one possible carrier
```

```
text --Lexer, Parser (read the Signature)--> Expression
Expression --print / pretty--> text
Expression --Interpretation<C> + Environment<C>--> C      C = double, Rational, FiniteFieldElement, Value, ...
Expression --Substitution, simplify, differentiate--> Expression
Expression --fold--> anything
```

## Mathematical model

| Math | Class | Category-theory reading |
|---|---|---|
| Sort (type of a term) | `Sort` | object |
| Operation symbol `f : s₁ × … × sₙ → s` | `Operator` | generating (multi)morphism |
| Many-sorted signature Σ | `Signature` | presentation of a Lawvere theory |
| Terms over Σ with variables X | `Expression` | free Σ-algebra T_Σ(X), with binding |
| Σ-algebra with carrier A | `Interpretation<A>` | algebra for the signature functor |
| Many-sorted Σ-algebra | `Interpretation<Value>` | one carrier per sort |
| Assignment X → A | `Environment<A>` | arrow out of the generators |
| Evaluation | `evaluate` | unique homomorphism T_Σ(X) → A |
| Substitution X → T_Σ(Y) | `Substitution`, `compose` | Kleisli arrow and its composition |

The [category](category.md) module builds the syntactic category on these.

## Syntax

### Sorts, operators, signatures
- **`Sort`** is a name, so any module can add one. Built in: `Real`, `Bool`, `Set`, `Function`, and the wildcard `Any`.
- **`Operator`** is data: name, symbol, arity, sorts, `Notation`, precedence. It carries no evaluation code. Its constructor enforces the shape the parser relies on.
- **`Signature`** owns operators at stable addresses. Terms hold a `const Operator*`, so **a Signature must outlive every expression built from it**; `standard()` always does. Operators compare by *name*, so trees from an extended copy still match.
- **Overloads:** several operators may share a symbol if their argument sorts differ. Trees are built bottom-up with known sorts, so `resolve` picks the one that fits; an exact match beats `Any`. Overloads share precedence, because the parser needs it before it has read the operands.
- **Aliases** (`∈`, `≤`, `π`, ...) are read, never printed.
- **Reserved words:** atoms, functions, binders and word operators can't be variable names, since their text would parse back as something else.

`Signature::standard()`:

| Group | Spelling (aliases) | Sorts | Precedence |
|---|---|---|---|
| Logic | `or` (`∨`), `and` (`∧`), prefix `not` (`¬`) | Bool | 2, 3, 4 |
| Relations | `<` `<=` (`≤`) `>` `>=` (`≥`) | Real × Real → Bool | 5 |
| Equality | `=` (`==`) `!=` (`≠`) | s × s → Bool, for s = Real, Bool, Set | 5 |
| Membership, inclusion | `in` (`∈`), `subset` (`⊆`) | Real × Set, Set × Set → Bool | 5 |
| Set operators | `U` (`∪`), `\` (`∖`); `∩` | Set × Set → Set | 7; 8 |
| Arithmetic | `+ -`; `* /`; prefix `-`; `^` (right-assoc) | Real | 10; 20; 30; 40 |
| Factorial | postfix `!` | Real | 50 |
| Functions | `sin cos tan asin acos atan exp log sqrt abs` (inverses take principal values) | Real → Real | |
| Derivatives | `diff(y, x, ...)`: an unknown function differentiated (no numerical value; for [diffeq](diffeq.md)) | Real × Real … → Real | |
| Set functions | `complement(A)`, `cardinality(A)` | Set → Set, Set → Real | |
| Conditional | `if(c, a, b)` | Bool × s × s → s, for s = Real, Bool, Set | |
| Binders | `sum` (`∑`) `prod` (`∏`) `integral` (`∫`): `sum(i, lo, hi, body)` | Real × Real × Real → Real | |
| Quantifiers | `forall` (`∀`) `exists` (`∃`): `forall(x, A, P)` | Set × Bool → Bool | |
| Set-builder | `{x in A \| P}` | Set × Bool → Set | |
| Functions as values | `lambda(x, body)` (`λ`); `apply(f, a)`, or `f(a)` for a declared Function | Real → Function; Function × Real → Real | |
| Set literals | `[a, b]` `[a, b)` `(a, b]` `(a, b)`, `{a, b, c}`, `∅` (`emptyset`), `ℝ` (`reals`) | → Set | |
| Constants | `pi` (`π`) `e` `inf` (`∞`); `true` `false` | Real; Bool | |

So `-x^2` is `-(x^2)`, `2^3^2` is `2^(3^2)`, and `x in A U B and y < 3` is `(x in (A U B)) and (y < 3)`.

### Terms
- **Four node kinds:** `Constant`, `Variable`, `Apply(op, args)`, `Bind(op, variable, operands)`. A new operator is one `Signature::add()`, never a class.
- `Apply` and `Bind` check arity and sorts when built, so **every tree that exists is well-sorted**.
- A `Constant` is finite and non-negative: `-3` is `neg(3)`, so that text and trees correspond.
- **Scope:** a `Bind`'s variable is in scope only in its last operand, the body. In `sum(i, 1, i, i)` the upper bound is a free `i`.
- **Equality is α-equivalence:** `equals` ignores bound names, and `hash` uses de Bruijn indices to match.
- `core::build` has convenience constructors over the standard signature.

### Parser and printers
- **Two readers, one tree.** `parse::Parser` reads the plain syntax and `parse::LatexParser` reads LaTeX math. Both build nodes through `Signature::resolve` and the sort-checked constructors, so a tree doesn't record which syntax it came from.
  - **LaTeX lexer:** its own, turning commands into the Signature's symbols (`\cup` → `U`, `\le` → `<=`).
  - **Letters:** each letter is its own variable, as LaTeX renders it, so `xy` is x·y. Longer names come from subscripts (`x_1` → `x₁`, `v_{max}` → `v_max`) or `\operatorname{…}`.
  - **Scripts and binders:** a script is a braced group or one character. `\sum`'s body runs to the next `+`/`-`; `\int`'s body ends at its `dx`.
  - **Inverse functions:** `\arcsin`, and `\sin^{-1}` as textbooks write it, read as `asin` (also `acos`, `atan`). Any other negative power of a function is refused as ambiguous.
  - **Everything else:** operators without a LaTeX form are reached by name, as `\operatorname{if}(…)`.
- **`latex(expr)`** reuses `pretty()`'s parenthesis rules, and prints names and numbers so that the reader reads them back. Numbers never get an exponent (`1e-05` would read as 1·e − 5). Like the other printers, it round-trips: `LatexParser().parse(latex(e))` equals `e`, tested on 4,000 random trees.
- **Pratt parser** driven by the signature's precedences; the lexer matches its symbols longest-first. Neither needs a change for a new operator.
- **Declared sorts:** text can't show a variable's sort, so `parse(source, {{"A", Sort::Set()}})` declares it. Undeclared names are Reals.
- **Brackets:** `(` is a grouping unless a comma follows the first expression, which makes it an interval. `[[` opens a list of lists (a matrix, if the signature has one); `[1, 2]` is an interval, so linalg writes vectors as `vec(1, 2)`.
- **Primes:** a name may end in primes (`y'`, `y''`), which [diffeq](diffeq.md) reads as derivatives; to core they are ordinary names.
- **Implicit products** need adjacency (`2x`, `(a)(b)`, not `2 x`) and bind like `*`: `1/2x` is `(1/2)*x`.
- **Two printers:** `toString()` is canonical and fully parenthesised; `pretty()` keeps only the parentheses precedence needs.
- **Round trip:** parsing either text gives back an equal tree, given the declared sorts. Numbers print as the shortest text that parses back exactly.
- The text that interval, finite, union and intersection sets print with `sets::Set::toString()` parses too.

## Working with trees
- **`fold`** collapses a tree bottom-up. Its three-handler form throws on a binder rather than mishandle one.
- **`transform`** rewrites bottom-up and is **not scope-aware**; `Substitution` is.
- **`Substitution`** is simultaneous, sort-checked and capture-avoiding: it renames a bound variable (`i` → `i_1`) only when a replacement would otherwise be captured. `compose(s, t)` applies `s`, then `t`.
- **`simplify`** applies identities, exact rational folding and logic, set and `if` laws; it is idempotent. **`combine_like_terms`** also gathers terms and factors. Both treat identities as valid everywhere, so `0 * log(0)` becomes `0`.
  - `simplify` also decides comparisons of numbers, and gives exact values: `log(8)/log(2) → 3` (accepted only if p^n = q^m exactly), and `asin`, `acos`, `atan` at the standard arguments, from a small table parsed once.
- **`beta_reduce`** rewrites `apply(lambda(x, body), a)`.
- **`match`** (`Match.hpp`) matches a tree against a pattern whose free variables stand for subtrees.
  - A repeated variable must match equal trees, `+` and `*` also try the swapped order, and a `SlotTest` can reject a candidate.
  - `instantiate` puts the bindings into another tree.
  - The bindings are non-owning pointers into the subject. The solver's identities ([solve](solve.md#identities)) are built on it.

## Semantics

An `Interpretation<Carrier>` embeds numerals and gives operators meaning by name, in one of four ways:

| Method | The operator receives | Used for |
|---|---|---|
| `define` | evaluated arguments | most operators |
| `define_lazy` | unevaluated arguments | `if`, `and`, `or` |
| `define_binder` | evaluated bounds, and a callback that evaluates the body | `sum`, `integral`, `forall` |
| `define_closure` | the same, with a callback that owns copies of what it needs | `lambda`, set-builder |

`evaluate` is a visitor rather than a fold, because a binder's body is evaluated once per value, each time in a child `Environment`.

| Evaluator | Carrier | Covers |
|---|---|---|
| `evaluate_real` | `double` | arithmetic, functions, `sum prod integral` (numerical), `!` |
| `evaluate_exact` | `Rational` (64-bit; overflow throws) | `+ - * / ^` (integer exponents), `abs`, `!`, `sum`, `prod` |
| `evaluate_complex` | `std::complex<double>` | arithmetic and functions at their principal values, `i`, `sum prod`, `!` |
| `evaluate_value` | `Value` | the whole standard vocabulary |

- **`Value`** is a checked union of Real, Bool, Set, and `ValueObject`, the base class through which other modules add sorts without core knowing them.
- **`forall`/`exists`** need a set whose elements can be listed. A set-builder over an infinite set is a lazily tested `sets::PredicateSet`.
- **`=` on sets** is structural: `{1} = [1, 1]` is false. `subset`, `\` and `cardinality` are set-theoretic.
- **`Function`** pairs a rule with optional domain and codomain sets, and checks both when called.
- **The imaginary unit** is the atom `i`.
  - **Sort:** like every number it has sort Real, since there is one number sort. Only `evaluate_complex` gives it a value: `evaluate_real` throws for it, which is how real-only code (the solver's numerical search, quadrature) rejects it.
  - **Branch cuts:** `evaluate_complex` treats a zero imaginary part as +0 before `sqrt`, `log`, `pow` and the inverse functions. Negation and products produce −0 freely, and on the cut along the negative reals its sign would pick the wrong side: sqrt(−4) would be −2i.
  - **Simplify** reduces `i^n` by n mod 4, `i·i` to −1, and `x/i` to −x·i. It applies Euler's formula only where cos b and sin b come out exact (e^{iπ} = −1), so e^{ix} stays compact.
  - **Rectangular form** (`Complex.hpp`): `complex_parts` splits a tree into a + b i recursively.
    - Products expand with i² = −1, and quotients are multiplied by the conjugate.
    - `exp` goes through Euler's formula.
    - A power of `cos u + i sin u` goes through De Moivre's formula, recognised on the tree as written, before its parts simplify (cos(π/6) would hide the angle).
    - Anything else holding i (sin(i), 2^i) has no rectangular form here, and `rectangular` throws.

## Consumers outside core

| Consumer | What it does |
|---|---|
| `calculus` | `differentiate` (a rule table keyed by operator name, then `simplify`), several variables, Taylor polynomials, limits; see [calculus.md](calculus.md) |
| `linalg::signature()` / `evaluate_linear` | vector and matrix sorts, literals and overloads: `[[1, 2], [3, 4]] * vec(x, 1)` |
| `abstract_algebra::example::finite_field_interpretation` | `+ - * /` in Z/pZ. `^` is left undefined: its exponent would be reduced mod p, so `x^7` in F₇ would be `x^0` |
| `category::Morphism` | terms as arrows, interpretations as functors |

`examples/core/core.cpp` (`example_core`) shows parsing, evaluation in ℝ and F₇, binders, substitution, differentiation and sets.

## Errors

| Condition | Exception |
|---|---|
| Ill-sorted or malformed node, operator or overload; no overload fits; sort-incorrect substitution; three-handler `fold` meeting a binder | `std::invalid_argument` |
| Bad domain (`1/0`, `log(0)`, a quantifier over an infinite set, too many `sum` terms, an integral that doesn't converge); a `Value` of the wrong sort | `std::invalid_argument` |
| Malformed or ill-sorted text | `ParseError` (an `invalid_argument` with a `SourceSpan`) |
| Unbound variable; operator with no meaning; `Signature::get` of an unknown name; `Rational` overflow | `std::out_of_range` |

## Extending
- **An operator:** `add()` it to a signature that `extend`s `standard()`, then `define` it in a copy of an interpretation. For derivatives, `define` a rule in a copy of `DerivativeRules::standard()`.
- **A sort:** name a `Sort` and subclass `ValueObject`, as `linalg/interpretation.hpp` does.
- **An algebra:** a new `Interpretation<Carrier>`.
- **A source file:** `CORE_SRC` in the Makefile is a wildcard. A new test needs a `TESTS` entry and a rule, and links `$(SETS_SRC)` too.

## Design decisions

| Decision | Why |
|---|---|
| A separate `Bind` node | substitution and analysis must know which operand is in scope, and the body is evaluated repeatedly |
| Printer outside `parse/` | `Expression::toString()` calls it, and terms can't depend on the parser |
| Interpretations keyed by name, not `Operator*` | they work across signatures that share names |
| No identity element in `Operator::Properties` | an identity is a value in a carrier, not syntax |
| `π`, `∅`, ... are nullary `Apply`s | no extra node kind |
| `i` is a constant that binders may bind | `2 + 3i` reads as written, while sums indexed by i (`sum(i, 1, n, i^2)`, `\sum_{i=1}^{n}`) keep working. `Signature::allow_binding` marks it, and inside the body the parsers read `i` as the bound variable. A binder over `i` whose body also holds the constant is renamed when built (`sum(i_1, 1, 3, i_1 * i)`), so the printed text reads back as the same tree. |
| `Function` has one parameter; λ is Real → Real | sets contain reals only; more needs function sorts (roadmap) |
| Overloads are resolved bottom-up, without inference | every argument's sort is known when a node is built |
| No `Expression::children()` | `args()`, `operands()`, `fold` and `transform` cover every use |
| No hash-consing or shared subtrees | no benchmark asks for them |

## Example

```cpp
using namespace cppmath::core;
parse::Parser parser;

auto e = parser.parse("x^2 + 3x + 1");
Environment<double> env;  env.bind("x", 2.0);
evaluate_real(*e, env);                                         // 11
evaluate_exact(*parser.parse("1/3 + 1/6"));                     // 1/2

auto s = parser.parse("x in [0, 1) U {5} and not x = 1");
Environment<Value> venv;  venv.bind("x", Value::real(5));
evaluate_value(*s, venv).as_bool();                             // true

auto f = parser.parse("sum(i, 1, n, i * x)");
calculus::differentiate(*f, "x")->toString();                   // sum(i, 1, n, i)
Substitution sub;  sub.bind("x", *parser.parse("i"));
sub.apply(*f)->toString();                                      // sum(i_1, 1, n, (i_1 * i))
```
