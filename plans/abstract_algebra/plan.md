# abstract_algebra plan

_Last updated 2026-12-24 · status: **active**_

Models algebraic structures the way the coursework defines them. A structure is a carrier set together with operations: groups, rings, fields, vector spaces and Lie algebras, each with its element type. It is the "faithful mathematics" pillar of cppmath, and the place where concrete carriers for core's interpretations come from (F_p today).

How it is built (CRTP hierarchy, operations as objects): [docs/architecture/abstract_algebra.md](../../docs/architecture/abstract_algebra.md).

## Status

- **Abstract layer:** `AlgebraicStructure`, `AlgebraicElement`, `AlgebraicOperation`; CRTP `Group` (refined by `FiniteGroup` and `LieGroup`), `Ring`, `Field`, `VectorSpace`, `LieAlgebra` and their element types.
- **Identities:** each identity lives on its operation (`has_identity()`, `identity(structure)`). `identity()` is the additive/primary one; `Ring::one()` / `Field::one()` give the multiplicative one.
- **Quaternions** (`quaternion/`): the value type `Quaternion` (Hamilton product, inverse, rotations, `slerp`), the division ring `Quaternions` (ℍ) and the group `UnitQuaternions`. Their elements are plain `Quaternion` values, not `AlgebraicElement` subclasses (see the element-representation decision).
- **Lie theory** (`lie/`): `LieAlgebra` and `LieGroup`, with so(2), SO(2), so(3), SO(3), su(2), SU(2) (`UnitQuaternions`), and the Heisenberg algebra and group; `check_lie_axioms`, `body_velocity`, `integrate`, `bch`, `ad_matrix`, `killing_form`, `adjoint_matrix`, `differential`; the double cover SU(2) → SO(3). Group algorithms for any group in `group/GroupAlgorithms.hpp`.
- **Example types** (namespace `example`): `SymmetricGroup3`, `QuaternionGroup` (Q₈), `IntegerMod4`, `FiniteField` (prime moduli only), `R2VectorSpace`, `NumericVectorSpace`, `HeisenbergAlgebra`, `HeisenbergGroup`.
- **Abelian groups** (`group/AbelianGroup.hpp`): the fundamental theorem of finitely generated abelian groups (#31). It provides `smith_normal_form` over ℤ, `FinitelyGeneratedAbelianGroup` (free rank, invariant factors, elementary divisors; `==` is isomorphism) from cyclic orders or a presentation, `structure_of` a finite abelian group, `abelian_groups_of_order`, and `example::CyclicProduct`.
- **Core interop:** `finite_field_interpretation` in `field/FieldInterpretation.hpp` evaluates core expressions in F_p.
- **Tests:** `test_finite_field`, `test_structures`, `test_group`, `test_lie`, `test_field_interpretation`, `test_field_polynomial`, `test_quaternion`, `test_abelian`. Examples: `example_field`, `example_group`, `example_ring`, `example_vector_space`, `example_lie` (Heisenberg algebra and group), `example_rotation` (so(3), exp, integrating through gimbal lock), `example_adjoint` (BCH, Killing forms, the double cover), `example_quaternion` (the algebra) and `example_gimbal_lock` (rotations against Euler angles).

**Known issues**
- `field/Field.hpp` and `field/FieldElement.hpp` include each other. It compiles only because of include guards and include order.
- `AlgebraicElement::value()` returns `int`, which bakes "elements are integers" into the base. Permutations, vectors and Lie elements return a meaningless 0.
- Example structures hand out elements whose parent is a *copy* of the structure (`make_shared(*this)`), not the structure itself.
- `src/abstract_algebra/**.cpp` include headers through `../../../include/...` relative paths, against the CLAUDE.md include rule.
- `*Element.cpp` files contain only a comment.
- `linalg::Vector` is disconnected from `VectorSpace`. This is shared with [linalg](../linalg/plan.md): it used to inherit `VectorElement`.

## Roadmap

- [ ] **1. Clean-up.**
  - Switch to `#include "cppmath/..."`.
  - Break the `Field.hpp` ↔ `FieldElement.hpp` cycle by forward-declaring, and move each `example::` type into its own header (`field/FiniteField.hpp`, ...).
  - Delete or fill the empty `*Element.cpp`.
  - Replace `int value()` with a per-type representation (decision below).
  - Hand out elements whose parent is the real structure (`enable_shared_from_this`, or structures always held by `shared_ptr`).
  - *Done when:* every header compiles on its own (`clang++ -fsyntax-only` per header) and the tests pass unchanged.
- [ ] **2. Polynomial rings** (the elements are ready: `FiniteFieldPolynomial`). `PolynomialRing<R>`: a `Ring` whose elements are [algebra](../algebra/plan.md)'s `Polynomial<T>` over a ring or field R. Tests: the ring axioms on samples, and division with remainder over a field.
- [ ] **3. Quotient structures.**
  - Z/nZ as a quotient of Z, replacing the hard-coded `IntegerMod4` with `IntegerMod<n>` or a runtime n.
  - Quotient groups G/N for a normal subgroup N.
  - F_p[x]/(f) for an irreducible f, giving the finite fields GF(pⁿ). Uses item 2, and `algebra::is_irreducible` to find the f (`algebra/factor.hpp`).
- [ ] **4. General symmetric groups Sₙ.** A `FiniteGroup`, generalising `SymmetricGroup3`, using [combinatorics](../combinatorics/plan.md)'s permutation generation; cycle notation, sign and order of an element.
- [ ] **5. Modules over rings,** generalising `VectorSpace` from fields to rings.
- [ ] **6. Field extensions and Galois groups:** degree, minimal polynomials, automorphisms of small extensions (exploratory).
- [ ] **7. Representations:** group homomorphisms into `linalg::Matrix` (permutation and regular representations), characters later. Needs [linalg](../linalg/plan.md) matrix basics (done).
- [ ] **8. More core interpretations:** Z/nZ (a ring, so `div` is undefined where there is no inverse) and group words (`a * b^-1`) evaluated in a finite group.
- [ ] **9. Reconnect `linalg::Vector` and `VectorSpace`:** for example, `Vector` as the element type of a `RealVectorSpace<n>` whose structure supplies the operations. Decided together with linalg.
- [ ] **10. Category theory (exploratory):** structures as objects and homomorphisms as morphisms. Ties to core's Signature/Interpretation view; see the [core plan](../core/plan.md) item 10.
- [x] **11. Quaternions:** ℍ as a division ring, unit quaternions as a group and as rotations of ℝ³.
- [ ] **12. A `DivisionRing` level** *(proposed)*: between `Ring` and `Field`, so ℍ isn't just a `Ring` with an extra `inverse`. Then octonions (not associative) would show where the tower ℝ ⊂ ℂ ⊂ ℍ ⊂ 𝕆 stops being a ring.
- [ ] **13. Lie theory** (a–f done; g open): Lie groups, and their Lie algebras as the tangent space at the identity. In stages, each with its own tests:
  - [x] **a. Lie algebras as vector spaces.** `LieAlgebra`: a vector space (arithmetic from coordinates) with a bracket; `check_lie_axioms` checks bilinearity, antisymmetry and the Jacobi identity on samples. Instances:
    - so(3), the skew-symmetric matrices, ≅ (ℝ³, ×) through the hat map v ↦ v̂ (v̂ w = v × w) and its inverse, vee;
    - su(2), the pure quaternions with [p, q] = pq − qp (twice the cross product, as `example_quaternion` shows);
    - the existing Heisenberg algebra.
  - [x] **b. A `LieGroup` interface:** a group that is also a smooth manifold of some dimension, with `exp` from its Lie algebra and a local `log` back. Instances:
    - SO(2) (angles) and SO(3) (rotation matrices, from [geometry](../geometry/plan.md)): exp is Rodrigues' formula;
    - SU(2) ≅ `UnitQuaternions`: exp(v) = cos|v| + sin|v| v/|v|;
    - the Heisenberg group, nilpotent, so exp is a finite sum;
    - still to come: SE(3), the rigid motions (rotation plus translation).
    - *Tests:* exp(log g) = g, and d/dt exp(tX) at 0 is X (numerical derivative, as `test_diff` does).
  - [x] **c. Tangent spaces:** the Lie algebra is the tangent space at the identity, and left translation moves it to every point. Integrate an angular velocity ω(t) by g ← g exp(ω dt): on SU(2) this is the gimbal-lock-free integrator `example_gimbal_lock` points towards. *Tests:* constant ω gives exactly exp(tω). Shown in `example_rotation`.
  - [x] **d. Exp of a sum and the bracket:** exp(X) exp(Y) ≠ exp(X + Y) unless [X, Y] = 0. The Baker–Campbell–Hausdorff series log(exp X exp Y) = X + Y + ½[X, Y] + … checked numerically on so(3), and exactly on the Heisenberg group, where it stops after the bracket term. `bch` (to order 4).
  - [x] **e. Adjoint representations:** Ad_g(X) = g X g⁻¹ (`LieGroup::adjoint`, exact for each group) and ad_X(Y) = [X, Y], as matrices (`adjoint_matrix`, `ad_matrix`). The Killing form (`killing`, `killing_form`) is negative definite for so(3) (compact) and zero for the Heisenberg algebra (nilpotent).
  - [x] **f. Homomorphisms:** the double cover SU(2) → SO(3) (`double_cover`), with kernel {±1}, and the isomorphism su(2) ≅ so(3) it induces on the algebras (`double_cover_algebra`, v ↦ 2v). Generic `is_homomorphism`, `kernel`, `differential`, `is_lie_algebra_homomorphism`. Ties to item 10.
  - [ ] **g. Matrix Lie groups in general:** GL(n), SL(n), O(n), U(n), with the matrix exponential and logarithm from [linalg](../linalg/plan.md) item 10 (`expm`, `logm`, done).

## Performance

- **Cayley tables** for finite structures: precompute each operation as a flat `n × n` table indexed by element ordinals, making composition an O(1) lookup. Benchmark against computing the operation (`benchmarks/abstract_algebra/bench_cayley.cpp`), for S₅ and GF(p) of various sizes.
- **Batched modular arithmetic** in F_p with SIMD (vectors of residues), with the scalar loop as baseline.

## Connections

- **Needs:** [algebra](../algebra/plan.md) (polynomials), [geometry](../geometry/plan.md) (rotations, for Lie groups), [calculus](../calculus/plan.md) (tangent vectors as derivatives), [number_theory](../number_theory/plan.md) (primality, modular inverse; `FiniteField`'s private `checked_prime` and extended Euclid should come from there), [combinatorics](../combinatorics/plan.md) (permutations), [linalg](../linalg/plan.md) (representations).
- **Offers:** carriers and interpretations to [core](../core/plan.md).

## Decisions needed

- **Element representation:** replace `int value()` with what? A template value type, or no common accessor at all? Quaternions already use plain values, which works with the existing structure templates.
- **Library vs examples:** which structures graduate from `example::` into the library proper (Z/nZ, GF(pⁿ), Sₙ)?
- **Dependency direction with number_theory:** `abstract_algebra` → `number_theory` seems natural (fields need primality and inverses).
- **Decided:** `LieGroup` and `FiniteGroup` both refine an element-agnostic `Group`; discrete structures keep `AlgebraicElement` elements, continuous ones use plain values (see the architecture doc).
- **Rings vs fields:** should `Field` derive from `Ring` (it doesn't today), so field code can be used where a ring is expected?
