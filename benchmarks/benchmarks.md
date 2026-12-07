# Benchmarks

Timing harnesses for cppmath modules, mostly SIMD vs. scalar comparisons. Layout: `benchmarks/<module>/bench_*.cpp`.

```sh
make benchmarks       # builds every benchmarks/*/*.cpp with -O3 (+ -mavx on x86_64)
make run-benchmarks
```

| Benchmark | What it measures |
|---|---|
| `linalg/bench_vector_simd` | `Vector` add, in-place add, dot product, magnitude: scalar vs SIMD (`utils/simd.hpp`), n = 10³, 10⁵, 10⁷ |
| `linalg/bench_matmul` | `multiply`: naive, reordered, blocked, SIMD micro-kernel, threaded; n = 64 … 1024, GFLOP/s |
| `linalg/bench_lazy` | `a + b + c + d`: eager operators vs expression templates vs a hand-written loop |
| `linalg/bench_decomposition` | LU, QR, Cholesky, `eigenvalues`, `symmetric_eigen`, `expm` at n = 50 … 400 |
| `algebra/bench_polynomial` | `evaluate_many` scalar vs SIMD (NEON/AVX), 200,000 points, degrees 4, 16, 64 |
| `numerics/bench_root_newton` | `newton_sqrt` vs `std::sqrt` (speed + mean abs error) |
| `numerics/bench_quadrature` | evaluations against error for trapezoid, Simpson, Gauss–Legendre, adaptive Simpson and Gauss–Kronrod |

**The harness:** `utils/benchmark.hpp` runs each case once to warm up, then `runs` times, and reports the minimum and median; `do_not_optimize` keeps the optimiser from deleting work whose result is unused. New benchmarks should use it. Record results below with the machine, compiler and flags.

## Results

_Record runs here (machine, compiler, flags, numbers) so before/after comparisons are possible._

### `algebra/bench_polynomial` (2026-11-29)

Apple M2, Apple clang, `-O3`, 25 runs, median milliseconds for 200,000 points.

| Degree | Scalar | SIMD (NEON) | Speed-up |
|---|---|---|---|
| 4 | 0.810 | 0.232 | 3.5x |
| 16 | 1.413 | 0.411 | 3.4x |
| 64 | 7.469 | 1.869 | 4.0x |

### linalg (2026-12-07)

Apple M2 (8 cores), Apple clang 17.0.0, `-O3` (NEON: 2 doubles per register). Medians.

**`bench_vector_simd`** (ms per run; each run repeats the operation 2000 / 20 / 1 times for n = 10³ / 10⁵ / 10⁷):

| Operation | n | Scalar | SIMD | Speed-up |
|---|---|---|---|---|
| add | 10³ | 0.463 | 0.560 | 0.83x |
| add | 10⁵ | 0.514 | 0.512 | 1.01x |
| add | 10⁷ | 7.55 | 7.57 | 1.00x |
| add_assign | 10⁵ | 0.419 | 0.423 | 0.99x |
| dot | 10³ | 1.546 | 0.251 | 6.2x |
| dot | 10⁵ | 1.743 | 0.347 | 5.0x |
| dot | 10⁷ | 8.78 | 2.61 | 3.4x |
| magnitude | 10⁷ | 8.76 | 1.50 | 5.8x |

- The element-wise operations tie because clang auto-vectorises the "scalar" loop at `-O3`. With `-fno-vectorize -fno-slp-vectorize`, NEON is about 2x faster (add, n = 10³: 1.44 vs 0.72 ms). Runs at n = 10³ vary by ±30% from build to build (code layout), so the 0.83x there is within noise; an isolated test of the same loops found them equal.
- Reductions win because the scalar sum is a serial dependency chain the compiler may not reorder. At n = 10⁷ (80 MB per vector) memory bandwidth caps the dot product.

**`bench_matmul`** (GFLOP/s, n x n doubles):

| n | Naive | Reordered | Blocked | SIMD | SIMD, 8 threads |
|---|---|---|---|---|---|
| 64 | 1.3 | 7.4 | 8.7 | 19.3 | 4.5 |
| 128 | 2.6 | 16.1 | 16.1 | 40.5 | 41.7 |
| 256 | 2.3 | 14.0 | 13.9 | 40.9 | 121 |
| 512 | 1.9 | 13.5 | 13.8 | 40.4 | 153 |
| 1024 | 1.7 | 13.6 | 11.6 | 39.0 | 140 |

Blocking for the cache doesn't beat the reordered loop on this chip, even at n = 2048 (10.8 vs 13.0 GFLOP/s); the register-tiled micro-kernel is what pays. Block sizes MC = 64, KC = 256, NC = 512 were the best of six tried at n = 2048 (within 5% of each other). Threads lose at n = 64 (start-up cost), which is why `threads = 0` stays single-threaded below 128³. See [docs/architecture/linalg.md](../docs/architecture/linalg.md).

**`bench_lazy`** (ms; r = a + b + c + d):

| n | Eager | Lazy | Hand loop | Eager / lazy |
|---|---|---|---|---|
| 100 | 3.79 | 1.46 | 1.34 | 2.6x |
| 10⁴ | 1.71 | 0.87 | 0.88 | 2.0x |
| 10⁶ | 2.20 | 0.92 | 0.96 | 2.4x |
| 10⁷ | 23.6 | 10.6 | 10.6 | 2.2x |

**`bench_decomposition`** (median ms):

| | 50 | 100 | 200 | 400 |
|---|---|---|---|---|
| LU | 0.048 | 0.265 | 1.17 | 4.99 |
| QR (Householder) | 0.027 | 0.122 | 1.05 | 8.76 |
| Cholesky | 0.010 | 0.071 | 0.634 | 5.89 |
| eigenvalues (QR algorithm) | 0.236 | 1.72 | 12.9 | 94.7 |
| symmetric_eigen (Jacobi) | 0.749 | 6.56 | 62.5 | 1010 |
| expm | 0.301 | 2.12 | 12.6 | 104 |

Before the row-oriented updates, QR took 32.1 ms at n = 400 and the QR algorithm 120 ms; before `expm` used the SIMD `multiply`, it took 1005 ms.

### `numerics/bench_quadrature` (2026-12-07)

Apple M2, Apple clang 17.0.0, `-O3`. Evaluations of f, and the error reached.

| Rule | exp(x) on [0, 1] | 1/(10⁻⁴ + x²) on [−1, 1] (a peak of width 0.01) |
|---|---|---|
| trapezoid, n = 4096 | 4097 evaluations, error 8.5e-9 | 4097, 8.0e-8 |
| Simpson, n = 4096 | 4097, 8.9e-16 | 4097, 8.5e-13 |
| Gauss–Legendre, n = 10 | 10, 4.4e-16 | 10, 2.8e+2 |
| Gauss–Legendre, n = 80 | 80, 2.2e-16 | 80, 1.1e+2 |
| adaptive Simpson, tol 1e-10 | 129, 6.7e-16 | 18473, 5.7e-14 |
| Gauss–Kronrod, tol 1e-10 | 60, 2.2e-16 | 420, 0 |

- On the smooth integrand Gauss–Legendre reaches machine precision with 10 evaluations, where Simpson needs thousands: a Gauss rule is exact to degree 2n − 1, Simpson's only to 3.
- On the peak, every fixed rule fails until its grid resolves the width (Gauss–Legendre is still wrong at 80 points). The adaptive rules concentrate their points there, and Gauss–Kronrod, which refines high-order panels, needs 44 times fewer evaluations than adaptive Simpson at the same tolerance.
- `gauss_legendre` computes its nodes on every call (Newton on Pₙ, O(n²)), which is most of its time at n = 80: for repeated use, compute `gauss_legendre_rule(n)` once.
