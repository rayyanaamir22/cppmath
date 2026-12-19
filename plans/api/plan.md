# api plan

_Last updated 2026-12-19 · status: **active** · engine side of issue #25 done; the UI is in `cppmath-ui`_

Answers with their working, for user interfaces: the step log in core, steps recorded by the solver and by calculus, and one JSON entry point. How it is built: [docs/architecture/api.md](../../docs/architecture/api.md).

## Status

- `core/Steps.hpp`: `Step`, `StepLog` (nesting, checkpoints), `step_latex`, `to_text`.
- Steps from `solve::solve`, `calculus::differentiate`, `antiderivative`, `limit` and `definite_integral`; each identity in the rule book has an explanation.
- `api/api.hpp`: `run` and `run_json` for seven operations, every one with steps; JSON writer and flat-object reader.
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
  - `simplify` broken into its rules.
- [ ] **A7. Graph data** *(proposed)*: `api` sampling a function on an interval, for plotting in the UI.
- [x] **A8. Fixes from testing the UI:** ODE steps, valid LaTeX in every title, a `syntax` option, long numerical answers shortened, errors without the function's name.
- [ ] **A9. Notes and errors with inline maths:** they are plain text now ("the factor x ^ 2 + 1 has only complex roots"), because the command line prints them too.
- [ ] **A10. Higher derivatives:** `order` for `derivative`, so d²/dx² is one request.

## The UI

The web front end is [cppmath-ui](https://github.com/rayyanaamir22/cppmath-ui), with its own `plan.md`. Engine problems found there are fixed here, or noted in the plan of the module they belong to.
