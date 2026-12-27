# linalg plan

_Last updated 2026-12-27 · status: **active** · roadmap items 1–11 done; next steps under "Later"_

Numerical linear algebra: vectors, matrices, decompositions and solvers. It is the main **SIMD/performance** module of cppmath, and the reference for how every SIMD path in the library is written and benchmarked (see the SIMD section of [CLAUDE.md](../../CLAUDE.md)).

How it is built: [docs/architecture/linalg.md](../../docs/architecture/linalg.md).

## Status

- **`Vector`:** concrete class of `double`, with bounds-checked `operator[]` and raw `data()`.
  - `vector_add`, `vector_sub`, `add_assign`, `sub_assign`, `dot_product` and `magnitude` take a `vectorize` flag: NEON on arm64, AVX with `-mavx`, through `utils/simd.hpp`. The operators use the scalar path.
  - Cross product and normalise are scalar.
- **`Matrix<T>`:** header-only, row-major flat storage.
  - Unchecked `operator()` and checked `at()`; literals `Matrix<double>{{1, 2}, {3, 4}}`, `identity`, `transpose`, `+ −`, scalar multiples, `Matrix × Vector`, `==`, `toString` in the parser's literal syntax, `approx_equal`.
  - The naive triple-loop `operator*` stays as the baseline; `multiply` (`matmul.hpp`) is the fast product.
- **Decompositions** (`decomposition.hpp`): LU with partial pivoting (solve, determinant, inverse), Householder QR (least squares), Cholesky; `solve_tridiagonal` in `banded.hpp`.
- **Eigenvalues** (`eigen.hpp`): power and inverse iteration, the Francis double-shift QR algorithm (complex pairs included), Jacobi for symmetric matrices.
- **Matrix functions** (`matrix_functions.hpp`): `expm`, `sqrtm`, `logm`.
- **Expression templates** (`lazy.hpp`), opt-in.
- **In expressions:** `det`, `inverse`, `solve`, and `exp`, `log`, `sqrt` of a matrix.
- **Empty file:** `src/linalg/matrix.cpp` (intentionally, since Matrix is header-only).
- **Tests:** `test_vector`, `test_matrix`, `test_matmul`, `test_lazy`, `test_decomposition`, `test_eigen`, `test_matrix_functions`, `test_linear`; `test_simd` for the shared helper.
- **Benchmarks:** `bench_vector_simd`, `bench_matmul`, `bench_lazy`, `bench_decomposition`, results in [benchmarks.md](../../benchmarks/benchmarks.md).
- **Examples:** `example_vector`, `example_matrix`, `example_decomposition`, `example_eigen`, `example_ml_pipeline`.

**Known issues**
- **`Vector` is disconnected from `abstract_algebra::VectorSpace`** (it used to inherit `VectorElement`). Shared with [abstract_algebra](../abstract_algebra/plan.md), item 9.

## Roadmap

- [x] **1. NEON and a shared SIMD helper.** `utils/simd.hpp` ([utils](../utils/plan.md) item 1): a pack type per ISA (AVX, NEON, scalar) and `for_each_pack`. `vector_add` / `vector_sub` use it, and `add_assign` / `sub_assign` give `+=` / `-=` the same paths. *Tests:* every path against scalar on lengths 0…17. *Benchmark:* the element-wise operations only tie clang's own auto-vectorisation at `-O3` (NEON is 2x faster than true scalar code); the reductions of item 2 are where the explicit path wins.
- [x] **2. Reductions.** SIMD `dot_product` and `magnitude` with four FMA accumulators: 5–7x faster on arm64, compared to the scalar path within a rounding tolerance.
- [x] **3. Matrix basics.**
- [x] **4. Fast matrix multiply** (`matmul.hpp`, `bench_matmul`): naive, reordered (i, k, j), blocked, and a register-tiled SIMD micro-kernel, 1.7 → 39 GFLOP/s on one M2 core at n = 1024.
- [x] **5. Decompositions and solvers** (`decomposition.hpp`): LU with partial pivoting, Householder QR, Cholesky, Thomas.
- [x] **6. Eigenvalues** (`eigen.hpp`): power iteration, inverse iteration, Hessenberg + Francis double-shift QR, Jacobi; stress-tested on 3000 random, sparse, integer and Jordan matrices.
- [x] **7. Core interpretation.** `linalg/interpretation.hpp`: sorts, literals, overloads and an interpretation, so `A * x = b` parses and evaluates, with `det`, `inverse`, `solve`, and matrix `exp`, `log`, `sqrt`; `test_linear`.
- [x] **8. Expression templates and parallelism**, both justified by benchmarks: `lazy.hpp` is 2–2.6x faster than eager `a + b + c + d` (as fast as a hand loop); threaded `multiply` reaches 140–150 GFLOP/s on 8 cores, and stays single-threaded below 128³ where threads cost more than they save.
- [x] **9. Benchmark discipline.** `utils/benchmark.hpp` ([utils](../utils/plan.md) item 3): warm-up, min and median, `do_not_optimize`; every linalg benchmark uses it, and the results are recorded with machine, compiler and flags.
- [x] **10. Matrix exponential and logarithm** (`matrix_functions.hpp`): `expm` by scaling and squaring with [6/6] Padé, `sqrtm` by Denman–Beavers, `logm` by inverse scaling and squaring with Gauss–Legendre (= Padé). For linear ODEs x' = Ax ([diffeq](../diffeq/plan.md) item 9) and matrix Lie groups ([abstract_algebra](../abstract_algebra/plan.md)).

- [x] **11. The fundamental theorem of linear algebra** (#31): `svd` by one-sided Jacobi with `rank` and `pseudo_inverse` (`svd.hpp`); `row_echelon`, `fundamental_subspaces` (exact bases of the four subspaces, rank–nullity) and `orthonormal_subspaces` (from the SVD) in `subspaces.hpp`. The solver's linear systems say how many unknowns are free, by rank–nullity.
- [ ] **12. Cross products in every dimension that has one.** A cross product on ℝⁿ is a bilinear a × b that is orthogonal to a and b and has |a × b|² = |a|²|b|² − (a·b)². One exists only for n = 0, 1, 3 and 7. These are one less than the dimensions 1, 2, 4 and 8 of ℝ, ℂ, ℍ and 𝕆, by Hurwitz's theorem on normed division algebras. In dimensions 0 and 1 it is identically zero, and ℝ² has none.
  - **`cross_product` for n = 7.** Use the octonion table: eᵢ × eᵢ₊₁ = eᵢ₊₃, indices mod 7 (the Fano plane). Today the function accepts only n = 3. Also allow n = 0 and 1, which give zero, and keep the `std::invalid_argument` for any other n.
    - The table is one choice of many. The 7D product is unique only up to rotation, and it is invariant under G₂ ⊂ SO(7).
    - Check it against the product from [abstract_algebra](../abstract_algebra/plan.md)'s octonions, item 12: a × b = Im(ab) for pure imaginary a and b.
  - **`perp_dot` in ℝ²:** a₁b₂ − a₂b₁. This scalar is the signed area, which ℝ² has instead of a cross product.
  - **Tests,** for n = 3 and n = 7:
    - orthogonality, the magnitude identity, and anticommutativity;
    - the Jacobi identity holds for n = 3 and fails for n = 7;
    - the identity a × (b × c) = (a·c)b − (a·b)c holds only for n = 3.
  - The Lie-bracket side is item 13h of the [abstract_algebra plan](../abstract_algebra/plan.md).

## Later

Not scheduled; each is a natural next step from what exists.
- **SVD, faster:** Golub–Kahan bidiagonalisation with implicit QR, for large matrices (the one-sided Jacobi `svd` is O(n³) per sweep); condition numbers.
- **QR with column pivoting**, to count the rank (QR now only tests for full rank).
- **Eigenvectors of general matrices:** accumulate the Schur vectors in the QR algorithm, then back-substitute; and balancing before the Hessenberg reduction, for badly scaled matrices.
- **Symmetric tridiagonal QR** in place of Jacobi for large symmetric matrices (Jacobi takes 1 s at n = 400).
- **Packing** A and B into contiguous panels in `multiply`, the step BLAS libraries take to go from ~60% to ~90% of peak.
- **A faster `LUDecomposition::solve(Matrix)`:** it solves column by column through `Vector`'s checked `operator[]`, which is most of `expm`'s remaining cost.

## Performance

This whole module is the performance track. The rules: every SIMD path has a scalar twin, a test that compares them, and a benchmark. AVX and NEON are both implemented, because development is on arm64. Alignment is not assumed (unaligned loads), unless storage is known to be aligned.

## Connections

- **Offers:** matrices and solvers to [stats](../stats/plan.md) (regression), [geometry](../geometry/plan.md) (transforms), [graph](../graph/plan.md) (spectra, via `eigen.hpp`), [diffeq](../diffeq/plan.md) (exp(tA), LU for implicit methods), [abstract_algebra](../abstract_algebra/plan.md) (representations), [algebra](../algebra/plan.md) (roots), [calculus](../calculus/plan.md) (Jacobians), and [core](../core/plan.md) (a matrix interpretation).
- **Needs:** [utils](../utils/plan.md) (`simd.hpp`, `benchmark.hpp`).

## Decisions needed

- **`Vector` and `Matrix<T>`:** should `Vector` become `Matrix`-compatible (a column matrix), or stay separate with `Matrix × Vector` only?
- **Templating `Vector`:** template it on the scalar type like `Matrix<T>`, or keep it `double`-only for SIMD simplicity?
- **Relation to `VectorSpace`:** decide together with [abstract_algebra](../abstract_algebra/plan.md).
