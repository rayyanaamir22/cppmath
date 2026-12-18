# api plan

_Last updated 2026-12-18 · status: **active** · engine side of issue #25 done; the UI is next, in `cppmath-ui`_

Answers with their working, for user interfaces: the step log in core, steps recorded by the solver and by calculus, and one JSON entry point. How it is built: [docs/architecture/api.md](../../docs/architecture/api.md).

## Status

- `core/Steps.hpp`: `Step`, `StepLog` (nesting, checkpoints), `step_latex`, `to_text`.
- Steps from `solve::solve`, `calculus::differentiate`, `antiderivative`, `limit` and `definite_integral`; each identity in the rule book has an explanation.
- `api/api.hpp`: `run` and `run_json` for seven operations; JSON writer and flat-object reader.
- `./example_solve --steps` prints the working as an outline.
- Tests: `test_steps`, `test_api`.

## Roadmap (engine)

- [x] **A1. Step log** in core.
- [x] **A2. Solver steps.**
- [x] **A3. Calculus steps:** derivatives, antiderivatives, limits, definite integrals.
- [x] **A4. `api::run` / `run_json`.**
- [x] **A5. CLI flag and docs.**
- [ ] **A6. Finer steps** *(proposed)*:
  - partial fractions written out before integrating;
  - the elimination as row operations;
  - `simplify` broken into its rules;
  - steps for ODE methods (the integrating factor, the characteristic equation).
- [ ] **A7. Graph data** *(proposed)*: `api` sampling a function on an interval, for plotting in the UI.

## The UI: `cppmath-ui` (a separate repository)

This section moves to that repository's `plan.md` when it is created.

**Stack:**
- **Engine:** cppmath as a git submodule, compiled to WebAssembly by Emscripten; embind exposes `api::run_json`.
- **Front end:** Vite and TypeScript, no framework.
- **Maths:** KaTeX typesets it; MathLive provides the math input and its virtual keyboard.
- **Hosting:** GitHub Pages, with no server.

**Layout:**

```
cppmath-ui/
  engine/cppmath/         git submodule, pinned to a commit of cppmath main
  engine/bindings.cpp     embind: exposes api::run_json to JavaScript
  engine/build.sh         em++ build of the needed sources → web/src/engine/cppmath.{js,wasm}
  web/src/                main.ts, keyboard.ts, steps.ts, worker.ts, latex.ts, styles.css
  .github/workflows/pages.yml
```

**Milestones:**
- [ ] **B0. The engine in the browser.**
  - `engine/build.sh` (`brew install emscripten`) with `em++ -std=c++17 -O2 -fexceptions --bind -sMODULARIZE -sEXPORT_ES6 -sALLOW_MEMORY_GROWTH`.
  - Sources: core, sets, algebra, number_theory, calculus, numerics, solve, api, and the diffeq ODE sources. Leave out `linalg/matmul.cpp` (`std::thread`).
  - A Web Worker runs the engine.
  - *Done when:* a bare page solves `x^2 = 2` and renders the answer with KaTeX.
- [ ] **B1. The calculator, Symbolab-style.**
  - **Operation tabs:** Solve · Simplify · Derivative · Integral · Limit · Taylor · ODE, each showing its extra fields (variable, bounds, point and side, order).
  - **The input:** a MathLive `<math-field>`.
  - **Keyboard tabs:**
    - **Basic:** digits, `+ − × ÷`, fraction, xⁿ, √, ⁿ√, brackets, `= < ≤ > ≥`, x, y, π, e;
    - **Functions:** sin, cos, tan and their inverses, sinh, cosh, ln, log, eˣ, |x|, n!;
    - **Greek:** α β γ δ ε θ λ μ π σ φ ω and Γ Δ Σ Ω;
    - **Calculus:** d/dx, ∂, ∫, ∫ₐᵇ, lim, Σ, ∏, ∞, ′.
  - **Go button and Enter;** example chips under the input.
  - **`latex.ts`:** normalises MathLive's LaTeX for `LatexParser`, with a test corpus of every key's output.
- [ ] **B2. Answer and steps below it.**
  - An answer card: the result in KaTeX, the method, the notes.
  - A scrollable list of step cards: the title (inline maths rendered), the typeset result, and the detail behind a toggle.
  - Sub-steps collapsed under a chevron; "show all / hide steps".
  - Errors shown inline.
- [ ] **B3. Polish:** history (localStorage), dark mode, a phone layout, copy as LaTeX, shareable links (`?op=solve&q=…`).
- [ ] **B4. Deploy:** a GitHub Actions workflow (emsdk + npm build) to GitHub Pages; link it from the personal website.
- *Later:* graphing (needs A7), a matrix tab, PDEs, and Photomath-style photo input (OCR).

**Verification:**
- **Engine in Node:** `node engine/test.mjs` runs the `test_api` cases against the WebAssembly build, which must give the same JSON as the native one.
- **LaTeX corpus:** Vitest checks the keyboard's LaTeX.
- **By hand:** every operation in the browser; the page stays responsive during a slow numerical solve.
