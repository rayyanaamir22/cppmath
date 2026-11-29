# Benchmarks

Timing harnesses for cppmath modules, mostly SIMD vs. scalar comparisons. Layout: `benchmarks/<module>/bench_*.cpp`.

```sh
make benchmarks       # builds every benchmarks/*/*.cpp with -O3 (+ -mavx on x86_64)
make run-benchmarks
```

| Benchmark | What it measures |
|---|---|
| `linalg/bench_vector_simd` | `Vector` add/sub with `vectorize=false` vs `true`, N = 1e6 |
| `algebra/bench_polynomial` | `evaluate_many` scalar vs SIMD (NEON/AVX), 200,000 points, degrees 4, 16, 64 |
| `numerics/bench_root_newton` | `newton_sqrt` vs `std::sqrt` (speed + mean abs error) |

**Caveat:** the `linalg::Vector` SIMD paths are AVX-only for now (`algebra` has NEON too). On arm64 (Apple Silicon) both runs are scalar. See [plans/linalg/plan.md](../plans/linalg/plan.md) (NEON support) and [plans/utils/plan.md](../plans/utils/plan.md) (the benchmark harness).

## Results

_Record runs here (machine, compiler, flags, numbers) so before/after comparisons are possible._

### `algebra/bench_polynomial` (2026-11-29)

Apple M2, Apple clang, `-O3`, 25 runs, median milliseconds for 200,000 points.

| Degree | Scalar | SIMD (NEON) | Speed-up |
|---|---|---|---|
| 4 | 0.810 | 0.232 | 3.5x |
| 16 | 1.413 | 0.411 | 3.4x |
| 64 | 7.469 | 1.869 | 4.0x |
