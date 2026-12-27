# abstract_algebra plan

_Last updated 2026-12-27 · status: **active**_

Models algebraic structures the way the coursework defines them. A structure is a carrier set together with operations: groups, rings, fields, vector spaces and Lie algebras, each with its element type. It is the "faithful mathematics" pillar of cppmath, and the place where concrete carriers for core's interpretations come from (F_p today).

How it is built (CRTP hierarchy, operations as objects): [docs/architecture/abstract_algebra.md](../../docs/architecture/abstract_algebra.md).

## Status

- **Abstract layer:** `AlgebraicStructure`, `AlgebraicElement`, `AlgebraicOperation`; CRTP `Group` (refined by `FiniteGroup` and `LieGroup`), `Ring`, `Field`, `VectorSpace`, `LieAlgebra` and their element types.
- **Identities:** each identity lives on its operation (`has_identity()`, `identity(structure)`). `identity()` is the additive/primary one; `Ring::one()` / `Field::one()` give the multiplicative one.
- **Quaternions** (`quaternion/`): the value type `Quaternion` (Hamilton product, inverse, rotations, `slerp`), the division ring `Quaternions` (ℍ) and the group `UnitQuaternions`. Their elements are plain `Quaternion` values, not `AlgebraicElement` subclasses (see the element-representation decision).
- **Lie theory** (`lie/`): `LieAlgebra` and `LieGroup`, with so(2), SO(2), so(3), SO(3), su(2), SU(2) (`UnitQuaternions`), and the Heisenberg algebra and group; `check_lie_axioms`, `body_velocity`, `integrate`, `bch`, `ad_matrix`, `killing_form`, `adjoint_matrix`, `differential`; the double cover SU(2) → SO(3). Group algorithms for any group in `group/GroupAlgorithms.hpp`.
- **Example types** (namespace `example`): `SymmetricGroup3`, `QuaternionGroup` (Q₈), `IntegerMod4`, `FiniteField` (prime moduli only), `R2VectorSpace`, `NumericVectorSpace`, `HeisenbergAlgebra`, `HeisenbergGroup`.
- **Abelian groups** (`group/AbelianGroup.hpp`): the fundamental theorem of finitely generated abelian groups (#31). It provides `smith_normal_form` over ℤ, `FinitelyGeneratedAbelianGroup` (free rank, invariant factors, elementary divisors; `==` is isomorphism) from cyclic orders or a presentation, `structure_of` a finite abelian group, `abelian_groups_of_order`, and `example::CyclicProduct`.
- **Galois groups** (`galois/`): `galois_group` of an irreducible polynomial over ℚ (exact up to degree 5; Sₙ and Aₙ proven beyond, others estimated), `frobenius_cycle_types` (Dedekind and Chebotarev), and `SplittingAlgebra`, the universal splitting algebra, where resolvents are computed exactly.
- **Core interop:** `finite_field_interpretation` in `field/FieldInterpretation.hpp` evaluates core expressions in F_p.
- **Tests:** `test_finite_field`, `test_structures`, `test_group`, `test_lie`, `test_field_interpretation`, `test_field_polynomial`, `test_quaternion`, `test_abelian`, `test_permutation`, `test_field_extension`, `test_galois`. Examples: `example_field`, `example_group`, `example_galois`, `example_ring`, `example_vector_space`, `example_lie` (Heisenberg algebra and group), `example_rotation` (so(3), exp, integrating through gimbal lock), `example_adjoint` (BCH, Killing forms, the double cover), `example_quaternion` (the algebra) and `example_gimbal_lock` (rotations against Euler angles).

**Known issues**
- `FiniteField` checks primality and computes inverses itself instead of using [number_theory](../number_theory/plan.md)'s (see the dependency decision).
- `linalg::Vector` is disconnected from `VectorSpace`. This is shared with [linalg](../linalg/plan.md): it used to inherit `VectorElement`.

## Roadmap

- [x] **1. Clean-up** (#43):
  - `#include "cppmath/..."` everywhere;
  - the abstract headers (`Field.hpp`, `FieldElement.hpp`, `Ring.hpp`, …) hold only abstract classes, and each example has its own header and source: `field/FiniteField`, `ring/IntegerMod4`, `vector/R2VectorSpace`, `vector/NumericVectorSpace`;
  - the empty `.cpp` files are gone;
  - `AlgebraicElement` has no `value()`: each element exposes what it holds (`residue()` for F_p and Z/4Z, `permutation()`, coordinates);
  - example structures derive from `std::enable_shared_from_this` and hand out elements that point to themselves (`self()`), so structures are made with `std::make_shared`.

  Every header compiles on its own.
- [x] **2. Polynomial rings** (#43): `PolynomialRing<T, R>` and `PolynomialQuotientRing<T, R>` (K[x]/(f), with units and inverses by Bézout), in `ring/PolynomialRing.hpp`.
- [ ] **3. Quotient structures.**
  - Z/nZ as a quotient of Z, replacing the hard-coded `IntegerMod4` with `IntegerMod<n>` or a runtime n.
  - Quotient groups G/N for a normal subgroup N: done for permutation groups (`QuotientGroup`, item 4).
  - F_p[x]/(f) for an irreducible f, giving the finite fields GF(pⁿ): done (`field/GaloisField`, #43), with Frobenius and the Galois group.
- [x] **4. Permutation groups** (#43, stage 1):
  - `Permutation`: cycle notation, cycle type, order and sign;
  - `PermutationGroup`: generated by permutations, with Sₙ, Aₙ, Cₙ and Dₙ, orbits, stabilisers, subgroups and their lattice, normal subgroups, normal closures, the commutator subgroup, the derived series and solvability;
  - `QuotientGroup` G/N.

  `SymmetricGroup3` stays as the example of `GroupElement` objects with a parent. *Later:* Schreier–Sims, for groups too large to list.
- [ ] **5. Modules over rings,** generalising `VectorSpace` from fields to rings.
- [ ] **6. Field extensions and Galois groups** (in part, #43): number fields ℚ(α) (`field/NumberField`: degree, inverses, minimal polynomials, trace, norm, embeddings, quadratic and cyclotomic fields) and GF(pⁿ) with its Galois group are done. Galois groups over ℚ are done too (`galois/GaloisGroup`, #43 stage 3): exact up to degree 5 from discriminants and resolvents, and from cycle types mod p with Jordan's theorems beyond. Open: factoring over a number field (for automorphisms and splitting fields); Stauduhar's method, or tables of transitive groups, to name the groups of degree 6 and 7 that aren't Aₙ or Sₙ; and the fundamental theorem (#43 stage 4).
- [ ] **7. Representations:** group homomorphisms into `linalg::Matrix` (permutation and regular representations), characters later. Needs [linalg](../linalg/plan.md) matrix basics (done).
- [ ] **8. More core interpretations:** Z/nZ (a ring, so `div` is undefined where there is no inverse) and group words (`a * b^-1`) evaluated in a finite group.
- [ ] **9. Reconnect `linalg::Vector` and `VectorSpace`:** for example, `Vector` as the element type of a `RealVectorSpace<n>` whose structure supplies the operations. Decided together with linalg.
- [ ] **10. Category theory (exploratory):** structures as objects and homomorphisms as morphisms. Ties to core's Signature/Interpretation view; see the [core plan](../core/plan.md) item 10.
- [x] **11. Quaternions:** ℍ as a division ring, unit quaternions as a group and as rotations of ℝ³.
- [ ] **12. A `DivisionRing` level, and the octonions.** A `DivisionRing` level goes between `Ring` and `Field`, so ℍ isn't just a `Ring` with an extra `inverse`. Then the octonions 𝕆, the 8-dimensional algebra that gives ℝ⁷ its cross product, show where the tower ℝ ⊂ ℂ ⊂ ℍ ⊂ 𝕆 stops being a ring.
  - **`Octonion`:** a plain value of 8 doubles, like `Quaternion`.
    - **The Cayley–Dickson construction:** an octonion is a pair of quaternions, with (a, b)(c, d) = (ac − d̄b, da + bc̄).
    - **Operations:** the conjugate, the norm, and the inverse x̄/|x|².
    - **The real and imaginary parts:** the imaginary part is ℝ⁷, which carries the 7D cross product of [linalg](../linalg/plan.md) item 12, a × b = Im(ab).
    - **Structure:** `Octonions`, a structure with two operations that is neither a `Ring` nor a `Field`, because multiplication is not associative.
  - **Tests:**
    - associativity fails;
    - 𝕆 is still *alternative*: x(xy) = (xx)y and (yx)x = y(xx);
    - the Moufang identities hold;
    - the norm is multiplicative, |xy| = |x||y|, which is what makes 𝕆 a normed division algebra;
    - every nonzero x has an inverse;
    - the quaternions sit inside 𝕆 as the pairs (a, 0).
  - **Hurwitz's theorem**, in the docs: ℝ, ℂ, ℍ and 𝕆 are the only normed division algebras over ℝ, which is why cross products exist only in dimensions 0, 1, 3 and 7.
- [ ] **13. Lie theory** (a–f done; g and h open): Lie groups, and their Lie algebras as the tangent space at the identity. In stages, each with its own tests:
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
  - [ ] **h. The cross product as a bracket.** Which (ℝⁿ, ×) are Lie algebras? Uses [linalg](../linalg/plan.md) item 12 and the octonions of item 12.
    - **n = 0, 1:** the product is zero, so ℝⁿ is the abelian Lie algebra.
    - **n = 3:** a Lie algebra isomorphic to so(3), through the hat map; this part is done. On the pure quaternions, [p, q] = pq − qp = 2 p × q.
    - **n = 7:** *not* a Lie algebra. The product is anticommutative, but the Jacobi identity fails. On the imaginary octonions, [x, y] = xy − yx = 2 x × y, and the commutator of an alternative algebra satisfies only the weaker *Malcev identity*. So (ℝ⁷, ×) is a Malcev algebra.
    - **Code:**
      - `LieAlgebra` keeps its meaning (the Jacobi identity holds), so ℝ⁷ is not made a `LieAlgebra`. An `AnticommutativeAlgebra` (a vector space with a bilinear, alternating product) goes underneath it instead.
      - `check_lie_axioms` reports which axiom fails.
      - A new `check_malcev_identity`: (xy)(xz) = ((xy)z)x + ((yz)x)x + ((zx)x)y.
    - **The Lie algebra that ℝ⁷ does have:** the derivations of 𝕆, the D with D(xy) = D(x)y + xD(y), are a Lie algebra under the commutator. That Lie algebra is g₂, of dimension 14. They are the null space of a linear system in D's 49 entries on Im 𝕆, which `linalg::fundamental_subspaces` can solve exactly. g₂ is the Lie algebra of G₂ = Aut(𝕆), the group that preserves the 7D cross product.
    - **Tests:**
      - the Jacobi identity holds for n = 3 and fails for n = 7 on a sample;
      - the Malcev identity holds for both;
      - dim Der(𝕆) = 14, and the derivations close under the commutator;
      - the Killing form of g₂ is negative definite, since g₂ is compact.

## Performance

- **Cayley tables** for finite structures: precompute each operation as a flat `n × n` table indexed by element ordinals, making composition an O(1) lookup. Benchmark against computing the operation (`benchmarks/abstract_algebra/bench_cayley.cpp`), for S₅ and GF(p) of various sizes.
- **Batched modular arithmetic** in F_p with SIMD (vectors of residues), with the scalar loop as baseline.

## Connections

- **Needs:** [algebra](../algebra/plan.md) (polynomials), [geometry](../geometry/plan.md) (rotations, for Lie groups), [calculus](../calculus/plan.md) (tangent vectors as derivatives), [number_theory](../number_theory/plan.md) (primality, modular inverse; `FiniteField`'s private `checked_prime` and extended Euclid should come from there), [combinatorics](../combinatorics/plan.md) (permutations), [linalg](../linalg/plan.md) (representations).
- **Offers:** carriers and interpretations to [core](../core/plan.md).

## Decisions needed

- **Decided (#43):** no common element accessor. Generic code uses `equals()` and the structure's operations; each element type exposes its own representation.
- **Decided (#43):** structures that hand out elements are owned by `std::shared_ptr` (`enable_shared_from_this`), so an element keeps its structure alive. A structure on the stack still offers its operations, but asking it for elements throws `std::logic_error`.
- **Library vs examples:** which structures graduate from `example::` into the library proper (Z/nZ, GF(pⁿ), Sₙ)?
- **Dependency direction with number_theory:** `abstract_algebra` → `number_theory` seems natural (fields need primality and inverses).
- **Decided:** `LieGroup` and `FiniteGroup` both refine an element-agnostic `Group`; discrete structures keep `AlgebraicElement` elements, continuous ones use plain values (see the architecture doc).
- **Rings vs fields:** should `Field` derive from `Ring` (it doesn't today), so field code can be used where a ring is expected?
