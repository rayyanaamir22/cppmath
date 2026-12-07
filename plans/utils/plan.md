# utils plan

_Last updated 2026-12-07 · status: **support module**_

Small helpers shared across modules. **Rule:** something belongs in utils only when at least two modules need it. Anything used by one module stays in that module.

## Status

- `utils/format.hpp`: `format_number(double)`, the shortest decimal text that parses back to exactly the same double. Used by [core](../core/plan.md)'s printer and [sets](../sets/plan.md)' `toString`; tested through `test_sets` and `test_expression`.
- `utils/simd.hpp`: one pack type per ISA (AVX with `-mavx`, NEON, scalar) with load, store, broadcast, add, sub, mul, fma and a horizontal sum, and `for_each_pack` (vector body, scalar tail). Used by [linalg](../linalg/plan.md); tested by `test_simd`.
- `utils/benchmark.hpp`: `measure` (warm-up, then min / median / mean of repeated runs) and `do_not_optimize`. Used by the linalg benchmarks.
- `include/cppmath/utils.hpp`: an empty stub (comments only), separate from the `utils/` folder.

## Roadmap

- [x] **1. `utils/simd.hpp`, the shared per-ISA helper.** Done; the older hand-written NEON/AVX paths in [algebra](../algebra/plan.md) (`evaluate_many`) and [numerics](../numerics/plan.md) (`second_difference`) could move onto it.
  - Thin wrappers for loading, storing, adding, multiplying and FMA on doubles, for AVX (x86_64), NEON (arm64) and scalar.
  - Plus a loop helper that runs the vector body over full lanes and a scalar tail.
  - First user: [linalg](../linalg/plan.md) item 1; then [stats](../stats/plan.md) and [numerics](../numerics/plan.md).
  - *Tests:* each wrapper against scalar arithmetic on every compiled ISA.
- [ ] **2. Floating-point comparison.** `approx_equal(a, b, abs_tol, rel_tol)`, with infinities equal to themselves, replacing the separate `double_eq` / `EPSILON` copies in `src/sets/*.cpp` (and similar ones elsewhere). Optionally `ulp_distance`.
- [x] **3. Benchmark harness.** A tiny header for `benchmarks/`: run a callable N times, report min, median and mean, and stop the compiler from removing the work (a `do_not_optimize` barrier). Used by the linalg benchmarks (the older algebra, numerics and solve ones still time by hand), so results are comparable and can be recorded in [benchmarks/benchmarks.md](../../benchmarks/benchmarks.md).
- [ ] **4. A span-like view** (`utils/view.hpp`), if [stats](../stats/plan.md) and [numerics](../numerics/plan.md) both want to accept "pointer + length" without copying (C++17 has no `std::span`).
- [ ] **5. Remove or repurpose `utils.hpp`.** It has no users. Delete it, or make it an umbrella header that includes `utils/*.hpp`.

## Performance

- The SIMD helper adds no overhead: its functions are `inline` wrappers of single intrinsics, and an isolated benchmark of the in-place add (helper vs hand-written NEON with the loads first vs scalar) found them equal within run-to-run noise.

## Connections

- **Offers:** formatting (core, sets), SIMD (linalg, stats, numerics, geometry), comparison (sets, geometry, numerics), benchmarking (all `benchmarks/`).
- **Needs:** nothing (a leaf module).

## Decisions needed

- **`utils.hpp`:** delete, or turn into an umbrella header?
