# combinatorics plan

_Last updated 2026-11-29 · status: **early** · scope beyond the fixes is *proposed*_

Counting and enumeration: factorials, binomial coefficients, sequences, permutations and combinations. It supplies [abstract_algebra](../abstract_algebra/plan.md) (Sₙ), [stats](../stats/plan.md) (the binomial distribution) and [graph](../graph/plan.md) (counting).

## Status

- `combo.hpp`: `fibonacci(n)`, `fibonacci_sequence(count)`, `factorial(n)`, `binomial_coefficient(n, k)`, `permutations(n, k)`, `catalan(n)`; `test_combo`.
- Results are exact, and anything that doesn't fit 64 bits throws `std::out_of_range`.

**Known limits**
- **Indexing:** `fibonacci` is 1-based (`fibonacci(1) == 0`) and `fibonacci(0)` throws. The standard convention is F₀ = 0, F₁ = 1 (see Decisions).

## Roadmap

- [x] **1. Correctness pass.** Binomials by the multiplicative formula with gcd reduction (correct whenever the answer fits), overflow checks, conventional exceptions, no shared memo table, dead checks removed.
- [ ] **2. More counting functions** *(proposed)*: nPk and Catalan are done; still open: multinomial coefficients, Stirling numbers of both kinds, Bell numbers, integer partitions p(n), derangements.
- [ ] **3. Generators** *(proposed)*: iterate permutations, k-combinations and subsets in lexicographic order. These feed [abstract_algebra](../abstract_algebra/plan.md)'s Sₙ.
- [ ] **4. Big results** *(proposed)*: an arbitrary-precision path (or `long double`/log-space approximations) for counts that don't fit 64 bits. Decide together with [number_theory](../number_theory/plan.md)'s Integer type.
- [ ] **5. Expressions** *(proposed)*: `factorial` and `binomial` as operators in core's signature, with interpretations. A postfix `n!` needs `Notation::Postfix` ([core](../core/plan.md) item 9).

## Performance

- `constexpr` tables for factorials up to 20! and binomials up to row 67 (everything that fits 64 bits), so lookups are compile-time constants. Benchmark the table against the multiplicative formula (`benchmarks/combinatorics/`).
- Pascal-row computation for many binomials at once.

## Connections

- **Offers:** permutations to [abstract_algebra](../abstract_algebra/plan.md); binomials to [stats](../stats/plan.md) and [calculus](../calculus/plan.md) (Taylor coefficients); spanning-tree and colouring counts to [graph](../graph/plan.md).
- **Needs:** [number_theory](../number_theory/plan.md) (gcd, for exact binomial reduction).

## Decisions needed

- **Fibonacci indexing:** switch to the standard F₀ = 0, F₁ = 1 (a breaking change to `test_combo`), or keep 1-based and document it?
- **Made, revisit if wrong:** overflow throws `std::out_of_range`, one of the two exception types CLAUDE.md names.
- **Arbitrary precision:** build a big-integer type here or in number_theory, or depend on none and stay within 64 bits?
