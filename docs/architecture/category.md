# Category Architecture

What to do next: [plans/category/plan.md](../../plans/category/plan.md).

## The syntactic category

| Category | Here |
|---|---|
| object | `Context`: typed variables `(x : Real, A : Set)`; names are labels, only the sorts matter |
| morphism Γ → Δ | `Morphism`: one expression over Γ's variables per variable of Δ |
| identity | each variable as itself |
| composition g ∘ f | `compose`: f's terms substituted, simultaneously, for g's variables |
| product | `product`: one context after the other; `first`, `second`, `pair` |
| functor to sets and functions | `evaluate` with an `Interpretation` |

The laws are theorems about core. Identity and associativity hold because core's substitution is simultaneous and capture-avoiding, and because `Expression::equals` ignores bound names. The functor law is the substitution lemma. `test_category` checks them on random morphisms, some using binders whose variables clash, and evaluates in exact rationals so that equality means equality.

The invariant of `Morphism` (right sorts, no stray variables) is checked at construction, so composition can't fail once the middle objects agree.
