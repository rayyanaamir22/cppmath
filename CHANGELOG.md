# Changelog

Versions follow [semantic versioning](https://semver.org). While the major version is 0, a minor release may change the API.

## 0.1.0

The first release. It gathers what the library can do so far.

### Symbolic engine
- **`core`:** parses plain text and LaTeX into immutable expression trees, prints them back as either, simplifies, substitutes, and evaluates them over the reals, exact rationals, complex numbers, sets, matrices or a finite field.
- **`solve`:**
  - exact answers for linear systems, polynomial and rational equations, and many equations with exponentials, logarithms, trigonometric functions, absolute values or one square root;
  - parameters by cases, and complex roots on request;
  - a numerical search for other equations in one unknown.
- **`calculus`:** derivatives, gradients, Jacobians and Hessians; antiderivatives; definite, double and line integrals; limits; Taylor polynomials; continuity.
- **`diffeq`:** ordinary differential equations by the classical exact methods, with a numerical fallback, and existence and uniqueness checks. Partial differential equations in two variables, by separation of variables, characteristics or finite differences.
- **`api`:** one call, `api::run_json`, that returns an answer with its step-by-step working as JSON.

### Algebra and number theory
- **`algebra`:** polynomials over any ring; real and complex roots; factoring over ℚ and finite fields; resultants and discriminants.
- **`abstract_algebra`:**
  - permutation groups, with subgroups, quotients and solvability; the classification of finitely generated abelian groups;
  - polynomial rings and their quotients, number fields, and the finite fields GF(pⁿ);
  - Galois groups of irreducible polynomials over ℚ, with the reasoning;
  - quaternions, Lie groups and Lie algebras.
- **`number_theory`:** primes, factorisation, modular arithmetic, and integers and rationals of any size.
- **`sets`:** intervals, finite sets and their combinations.

### Numerics
- **`linalg`:** vectors and matrices; LU, QR, Cholesky and singular value decompositions; eigenvalues; matrix exponential, logarithm and square root; a threaded matrix product. AVX and NEON paths, each tested against a scalar one.
- **`numerics`:** root finding, quadrature and ODE integrators.

### Early modules
`graph`, `geometry` (rotations only), `combinatorics` and `category` work but are small. `stats` is an empty placeholder.

### Using it
- `make lib` builds `build/libcppmath.a`.
- `cppmath/version.hpp` gives the version.
- MIT licence.

### Known limits
- **Solving:** no inequalities or nonlinear systems. Irreducible factors of degree 3 and up generally get numerical roots. The numerical search covers a finite interval, so it can miss solutions.
- **Antiderivatives:** some standard ones are missing, such as eˣ sin x, sec x and √(1 − x²).
- **Galois groups:** exact up to degree 5. From degree 6, only Sₙ and Aₙ are identified.
- **Factoring integers:** numbers with two large prime factors (around 20 digits each) are out of reach.
- **Building:** a Makefile only, tested with GCC on Linux and Clang on macOS. There is no CMake or package manager support, and Windows is untested.
