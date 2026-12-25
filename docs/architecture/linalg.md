# linalg: architecture

How the numerical linear algebra module is built. What to do next is in [plans/linalg/plan.md](../../plans/linalg/plan.md).

## Files

| Header | What it holds |
|---|---|
| `linalg/vector.hpp` | `Vector`: a vector in ℝⁿ of doubles; SIMD add, sub, in-place add/sub, dot product and magnitude behind a `vectorize` flag |
| `linalg/matrix.hpp` | `Matrix<T>`: dense, row-major, header-only; arithmetic, transpose, identity, `Matrix × Vector`, `approx_equal` |
| `linalg/matmul.hpp` | `multiply(A, B, algorithm, threads)`: naive, reordered, blocked and SIMD micro-kernel products, optionally threaded |
| `linalg/lazy.hpp` | expression templates: `lazy::evaluate(lazy::ref(a) + b + c)` in one loop |
| `linalg/banded.hpp` | `solve_tridiagonal` (the Thomas algorithm), for implicit 1-D PDE schemes |
| `linalg/decomposition.hpp` | `LUDecomposition`, `QRDecomposition`, `CholeskyDecomposition`, and the one-shot `solve`, `determinant`, `inverse`, `least_squares` |
| `linalg/eigen.hpp` | `power_iteration`, `inverse_iteration`, `eigenvalues` (Francis QR), `symmetric_eigen` (Jacobi) |
| `linalg/matrix_functions.hpp` | `expm`, `sqrtm`, `logm` |
| `linalg/svd.hpp` | `svd` (one-sided Jacobi), `SVD::rank`, `pseudo_inverse` |
| `linalg/subspaces.hpp` | the fundamental theorem of linear algebra: `row_echelon` and `fundamental_subspaces` (exact), `orthonormal_subspaces` (from the SVD) |
| `linalg/interpretation.hpp` | vectors and matrices as values of core expressions: `det([[1, 2], [3, 4]])`, `solve(A, b)`, `exp(A)` |
| `utils/simd.hpp` | (shared) the per-ISA pack type and operations: AVX, NEON or scalar |
| `utils/benchmark.hpp` | (shared) `measure` (min, median, mean of repeated runs) and `do_not_optimize` |

```mermaid
graph LR
    S[utils/simd] --> V[Vector]
    S --> MM[matmul]
    V --> M["Matrix&lt;T&gt;"]
    M --> MM
    M --> D[decomposition: LU, QR, Cholesky]
    D --> E[eigen]
    D --> F[matrix functions]
    E --> F
    MM --> F
    D --> I[interpretation: det, inverse, solve, exp, log, sqrt]
    F --> I
    V --> L[lazy]
    B[banded: Thomas] --> PDE[diffeq: Crank–Nicolson]
```

## Matrix

- **Storage:** one `std::vector<T>` in row-major order, entry (i, j) at `i * cols + j`. A row is contiguous, which is the direction the elimination loops below run in their inner loop.
- **Access:** `operator()` is unchecked (it sits in inner loops); `at()` checks and throws `std::out_of_range`, as `std::vector` does.
- **Header-only:** `Matrix<T>` is a template, so it lives in the header and `src/linalg/matrix.cpp` is empty. `Matrix × Vector` is the one non-template function (`Vector` is double-only); it is `inline`, so the header still needs no `.cpp`, but a program that calls it links `vector.cpp`.
- **Text:** `toString()` writes the parser's matrix literal, `[[1, 2], [3, 4]]`, with `utils::format_number` for doubles, so the text reads back to the same values.

## Decompositions

Each factorisation is a class that factorises once in its constructor (O(n³)) and then solves against any number of right-hand sides (O(n²) each). The free functions are one-shot wrappers.

### LU with partial pivoting: PA = LU

Gaussian elimination, recorded:
- At step k the row with the largest |entry| in column k (at or below the diagonal) is swapped up to be the pivot. Every multiplier l_ik = a_ik / a_kk then has |l_ik| ≤ 1, so the rows that are subtracted are never scaled up, and the rounding errors stay small in practice. Without pivoting, `[[0, 1], [1, 0]]` would fail outright, and `[[1e-20, 1], [1, 1]]` would lose every digit.
- L and U share one n × n matrix: U on and above the diagonal, the multipliers of L below it (L's unit diagonal is implicit). A swap exchanges whole rows, multipliers included, so L stays consistent with P.
- The permutation is stored as indices (`row i of PA is row perm[i] of A`), and its sign for the determinant.

**Singularity is a tolerance.** In floating point, elimination on a singular matrix rarely produces an exact zero pivot: for `[[1, 2, 3], [4, 5, 6], [7, 8, 9]]` the last pivot is about 10⁻¹⁶. A pivot is treated as zero when |pivot| ≤ n · ε · max|a_ij|, which is relative to the entries, so a matrix scaled by 10⁻²⁰ is not called singular because its numbers are small. The factorisation still completes when the matrix is singular (PA = LU holds), but `solve` and `inverse` throw `std::domain_error`, and `determinant` returns exactly 0.

Uses: `solve(A, b)`, `determinant` (the sign of P times the product of the pivots), and `inverse` (solving AX = I column by column). Computing A⁻¹ to solve a system is never necessary; `inverse` exists for when the inverse itself is wanted.

### QR by Householder reflections: A = QR

For m × n with m ≥ n.
- A reflection H = I − 2vvᵀ (|v| = 1) maps a vector x to ±|x| e₁ when v is along x ∓ |x| e₁. Step k reflects column k (from the diagonal down) onto the diagonal, which zeroes everything below it without disturbing the columns already done.
- **The sign:** the target is −sign(x₀)|x| e₁, so that v = x − α e₁ adds two numbers of the same sign in its first entry. The other sign would subtract nearly equal numbers when x is already close to a multiple of e₁, and v would be mostly rounding error.
- **Q is never formed while factorising.** Only the vectors v_k are kept. `apply_qt(b)` applies the reflections to b in O(mn), and `q()` builds Q explicitly only when asked.
- **Least squares:** since Q is orthogonal, |Ax − b| = |Rx − Qᵀb|. The bottom m − n rows of R are zero, so the best x solves the top n rows exactly, by back substitution. This avoids the normal equations AᵀAx = Aᵀb, which square the condition number (an A with κ = 10⁸ gives κ(AᵀA) = 10¹⁶, beyond double precision).
- **Rank:** without column pivoting the diagonal of R tells whether A has full rank (all |r_kk| above the tolerance) but doesn't count the rank. `least_squares` throws `std::domain_error` for a rank-deficient A.

### Cholesky: A = LLᵀ

For symmetric positive-definite A.
- l_jj = √(a_jj − Σ_k l_jk²), and below it l_ij = (a_ij − Σ_k l_ik l_jk) / l_jj, column by column.
- It succeeds exactly when A is positive-definite: the number under the square root stays positive. So trying it is also the cheapest test of definiteness, and the constructor throws `std::domain_error` when it fails (with the same relative tolerance as LU), `std::invalid_argument` when A isn't symmetric.
- It is stable without pivoting (the entries of L are bounded by the diagonal of A: l_ij² ≤ a_ii), and does n³/3 flops, half of LU's 2n³/3.

### Tridiagonal: the Thomas algorithm

`banded.hpp` is elimination specialised to three diagonals: O(n) time and no fill-in, no pivoting. That is stable for the diagonally dominant systems implicit PDE schemes produce. Crank–Nicolson in [diffeq](diffeq.md) solves one per time step.

## In expressions

`interpretation.hpp` adds `det(A)`, `inverse(A)` and `solve(A, b)` to the vocabulary, each calling the one-shot functions above. A singular matrix throws `std::domain_error` through `evaluate_linear`. `exp`, `log` and `sqrt` get overloads for a Matrix argument, the matrix functions below. Overload resolution picks them by the argument's sort, so `exp(0)` still means the real exponential.

Exact solving is a different path: `solve::solve` (the [solve](solve.md) module) does Gaussian elimination over ℚ on symbolic equations, so its answers are exact rationals. The decompositions here are for numerical matrices, where floating point is the point.

## Eigenvalues

- **Power iteration** multiplies a start vector by A and normalises, repeatedly. The component along the dominant eigenvector grows fastest, by |λ₁/λ₂| per step relative to the next. The eigenvalue is the Rayleigh quotient xᵀAx, and it stops on the residual |Ax − λx|, which also covers a negative λ (where x flips sign every step). With no single dominant eigenvalue (±λ, or a complex pair, as for a rotation) it can't converge, and throws.
- **Inverse iteration** is power iteration with (A − σI)⁻¹, whose dominant eigenvalue is 1/(λ − σ) for the λ nearest σ. One LU factorisation serves every step. If σ is exactly an eigenvalue, the matrix is singular and σ is nudged by a relative 10⁻¹⁰; the step then amplifies the wanted eigenvector by about 10¹⁰, so it converges in one or two iterations.
- **The QR algorithm** (`eigenvalues`) finds every eigenvalue:
  1. A Householder reduction to upper Hessenberg form (zero below the subdiagonal), by similarity transforms, which keep the eigenvalues. A QR step then costs O(n²) instead of O(n³), and keeps the Hessenberg form.
  2. Francis double-shift steps. Each is equivalent to two QR steps with the eigenvalues of the trailing 2 × 2 block as shifts, which drives the bottom subdiagonal entries to zero quadratically. When those shifts are a complex pair, doing the steps explicitly would need complex arithmetic. Instead, the first column of (H − σ₁I)(H − σ₂I) = H² − sH + tI is real (s and t are the shifts' sum and product), and has only three nonzeros. A 3 × 3 reflection that maps it to a multiple of e₁ creates a "bulge" below the subdiagonal. Further reflections chase the bulge down and off the bottom. By the implicit Q theorem the result is the same as the two shifted steps.
  3. Deflation: a negligible subdiagonal entry (|h_{k,k−1}| ≤ ε(|h_{k−1,k−1}| + |h_kk|)) splits the matrix. A 1 × 1 block at the bottom is a real eigenvalue, and a 2 × 2 block gives a pair from the quadratic formula. Of its two real roots, the one of larger magnitude is computed first and the other from the determinant, to avoid cancellation.
  4. Exceptional shifts every 10 steps without deflation break the rare cycles of the standard shifts (a cyclic permutation matrix is the classic case; `test_eigen` has one). The iteration budget is LAPACK's 30 · max(10, n) steps in all: a stress test over 3000 random, sparse, integer and Jordan-block matrices found that a cap of 30 steps per eigenvalue was too strict for defective eigenvalues, which converge only linearly.
- **Jacobi** (`symmetric_eigen`) applies plane rotations Jᵀ A J, each chosen to zero one off-diagonal pair. The angle is the smaller root (|θ| ≤ π/4), so each rotation disturbs A as little as possible. The off-diagonal mass falls by 2a_pq² per rotation, so the sweeps converge, quadratically at the end. The product of the rotations is the orthogonal V. It is slower than tridiagonal QR: each rotation updates two columns of a row-major matrix, so 1 s at n = 400. But it is simple and accurate even for tiny eigenvalues.

## The SVD and the four subspaces

- **One-sided Jacobi** (Hestenes): rotate pairs of columns of A until all are orthogonal.
  - **The rotation:** for columns p and q with Gram entries α = |a_p|², β = |a_q|² and γ = a_p·a_q, the rotation by the smaller angle with tan θ = t, where t solves t² + 2ζt − 1 = 0 and ζ = (β − α)/2γ, makes them orthogonal.
  - **The result:** once every pair is orthogonal to rounding, the column norms are the singular values, the normalised columns the left singular vectors, and the accumulated rotations V.
  - **Which matrix:** for m < n it runs on Aᵀ and swaps U and V.
  - **Why this method:** it is the column form of the Jacobi eigenvalue method on AᵀA, without forming AᵀA, whose condition number is squared. So small singular values keep their relative accuracy.
- **Completing U:** Jacobi gives only the r columns of U with σ > 0. Modified Gram–Schmidt against e₁, e₂, …, run twice for orthogonality to rounding, fills the other m − r. They are a basis of the left null space, which the four subspaces need.
- **Numerical rank:** the σ above max(m, n)·ε·σ₁, rounding's size in A.
- **The fundamental theorem of linear algebra** (`subspaces.hpp`), in Strang's three parts:
  - **Dimensions:** r, r, n − r and m − r for C(A), C(Aᵀ), N(A) and N(Aᵀ).
  - **Orthogonality:** N(A) ⊥ C(Aᵀ) and N(Aᵀ) ⊥ C(A).
  - **Orthonormal bases from the SVD.**
- **Exact bases:** `fundamental_subspaces` reads them off the reduced row echelon form, computed by Gauss–Jordan with exact pivots (`BigRational`).
  - **Column space:** A's pivot columns.
  - **Row space:** the nonzero rows of R.
  - **Null space:** the special solutions, one per free column.
  - **Left null space:** the special solutions of Aᵀ.

  `test_subspaces` checks every part of the theorem on random integer matrices of each rank, and checks the SVD's reconstruction and orthogonality on random low-rank matrices.

## Matrix functions

- **`expm`: scaling and squaring** (Golub & Van Loan, Algorithm 11.3.1). The Taylor series converges for every A, but for large ‖A‖ its terms grow before they shrink, and the cancellation ruins the result. So A is scaled by 2⁻ˢ until ‖A/2ˢ‖∞ ≤ 1/2. There the [6/6] Padé approximant D⁻¹N is accurate to about 3·10⁻¹⁶, and the result is squared s times. Products are most of the work, so it uses the SIMD `multiply`; that made it 10× faster at n = 400.
- **`sqrtm`: Denman–Beavers.** The iteration Y ← (Y + Z⁻¹)/2, Z ← (Z + Y⁻¹)/2 is Newton's method for X² = A, rewritten so it stays stable. Y converges quadratically to A^{1/2} and Z to A^{−1/2}.
- **`logm`: inverse scaling and squaring.** Repeated square roots bring A to I + E with ‖E‖ ≤ 1/4. Then log(I + E) = ∫₀¹ E(I + tE)⁻¹ dt is computed by 8-point Gauss–Legendre quadrature, which is exactly the [8/8] Padé approximant of log(1 + x), so it needs no separate coefficient table. log A = 2ᵏ log(I + E).
- **Principal branches:** sqrt and log are defined (real and principal) exactly when no eigenvalue lies on the closed negative real axis. Both check that first with `eigenvalues`, and throw `std::domain_error` with the offending eigenvalue, rather than letting an iteration fail obscurely.

## Matrix multiplication

`multiply(A, B, algorithm, threads)` keeps every stage of the standard optimisation side by side. `bench_matmul` times them; the numbers below are for n = 1024 on an Apple M2 (one core unless noted):

| Algorithm | GFLOP/s | What changed |
|---|---|---|
| `Naive` (i, j, k) | 1.7 | the inner loop walks down a column of B: a new cache line every step |
| `Reordered` (i, k, j) | 13.6 | row i of C += a_ik · row k of B: contiguous, and auto-vectorised |
| `Blocked` | 11.6 | Reordered on cache-sized tiles (see below) |
| `Simd` | 39.0 | a register-tiled micro-kernel (below) |
| `Simd`, 8 threads | 140 | bands of rows of C, one per thread |

- **Why blocking alone doesn't help here.** On the M2, the 16 MB L2 holds all of B up to n ≈ 1400, and the prefetcher streams rows of B well past that: at n = 2048, Blocked is still slower than Reordered. What limits Reordered is that every fused multiply-add also loads and stores an element of C. That is L1 traffic, and tiling for the cache doesn't reduce it.
- **The micro-kernel** holds a 4 × NR tile of C in registers for the whole k loop: NR = 4 packs = 8 doubles on NEON (16 accumulator registers of its 32), and 2 packs on AVX (16 registers). Each step loads NR/lanes packs of B and broadcasts 4 entries of A, then does 4 · NR/lanes FMAs. The loads per flop fall several-fold, and that is the 2.9× over Reordered. Edges that don't fill a tile use the Reordered loop.
- **Threads** split C into bands of rows, rounded to the micro-tile height. A band is written by one thread only, so no locking is needed. Starting a thread costs about what a 128³ product does, so `threads = 0` (automatic) stays single-threaded below that size.
- **Left out on purpose:** packing A and B into contiguous panels (what BLAS libraries do next, to reach 80–90% of peak). The kernel reaches about 60% of one core's peak without it.

## Lazy expressions

`lazy.hpp` builds `a + b + c + d` as a type, `Sum<Sum<Sum<Ref, Ref>, Ref>, Ref>`, whose `operator[](i)` computes `a[i] + b[i] + c[i] + d[i]`. `evaluate` runs one loop over it. The nodes are CRTP (`Expr<E>`), so there are no virtual calls, and the compiler inlines the whole tree into the loop body. Nodes hold pointers to the vectors, not copies, so an expression must be evaluated while its vectors live.

`bench_lazy` justifies it: eager `a + b + c + d` makes three temporaries, and lazy evaluation is 2–3× faster at every size, the same speed as a hand-written loop. It stays an opt-in namespace, so `Vector::operator+` keeps its simple eager meaning.

## SIMD

All SIMD in linalg goes through `utils/simd.hpp`:
- **The pack:** one SIMD register of doubles (`__m256d` with AVX, `float64x2_t` with NEON, a one-double struct otherwise), with `load`, `store`, `broadcast`, `add`, `sub`, `mul`, `fma` and `sum` (a horizontal add).
- **`for_each_pack(n, vectorize, body, tail)`** runs the pack body on whole packs and the scalar body on the rest. With `vectorize = false`, the scalar body is the whole loop. So each operation is written twice (per pack, per element) instead of once per ISA, and the scalar path is always there to compare against.
- **The guards** are `__AVX__` (set by `-mavx`, which the benchmarks pass on x86-64) and `__ARM_NEON`, not `__x86_64__`: an x86-64 build without `-mavx` can't compile AVX intrinsics.

What the benchmarks show on arm64 (`bench_vector_simd`, recorded in [benchmarks.md](../../benchmarks/benchmarks.md)):
- **Element-wise operations** (add, sub, in place): at `-O3`, clang auto-vectorises the scalar loop itself, so the explicit path only ties it. Built with `-fno-vectorize -fno-slp-vectorize`, NEON is about 2× faster than true scalar code. For large vectors both are limited by memory bandwidth.
- **Reductions** (dot product, magnitude): the scalar loop is a chain of dependent additions, and the compiler may not reassociate floating-point addition (that would change the result). So it is neither vectorised nor pipelined. The SIMD path uses four independent pack accumulators with FMA and is 5–7× faster. The order of summation differs, so the tests compare it to the scalar result with a rounding tolerance.

The decompositions are scalar: their inner loops are row updates (`row_i −= l · row_k`) that the compiler auto-vectorises, as long as they run along rows. Making QR and the Hessenberg reduction accumulate vᵀA row by row, instead of one column dot product at a time, made QR about 4× faster at n = 400 (`bench_decomposition`).
