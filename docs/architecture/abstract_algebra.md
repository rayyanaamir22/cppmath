# Abstract Algebra Class Architecture

Each algebraic structure is a CRTP template `Structure<Derived, Element>` over a common base, with its operations as `AlgebraicOperation` objects. What to do next is in [plans/abstract_algebra/plan.md](../../plans/abstract_algebra/plan.md).

```mermaid
classDiagram
    class AlgebraicStructure~Element~ { identity() contains() elements() order() }
    class Group~Derived, Element~ { operation() inverse() equal() compose() is_abelian() }
    class FiniteGroup~Derived, Element~ { element_order() center() conjugacy_classes() }
    class LieGroup~Derived, Element, Algebra~ { algebra() exp() log() distance() }
    class LieAlgebra~Derived, X~ { bracket_op() dimension() coordinates() add() scale() }
    class Ring~Derived, Element~
    class Field~Derived, Element~
    class VectorSpace~Derived, Element, Scalar~
    class AlgebraicOperation~Element, Structure~

    AlgebraicStructure <|-- Group
    Group <|-- FiniteGroup
    Group <|-- LieGroup
    AlgebraicStructure <|-- LieAlgebra
    AlgebraicStructure <|-- Ring
    AlgebraicStructure <|-- Field
    AlgebraicStructure <|-- VectorSpace
    LieGroup ..> LieAlgebra : exp / log
    Group o-- AlgebraicOperation : operation()
    LieAlgebra o-- AlgebraicOperation : bracket_op()
    Ring o-- AlgebraicOperation : addition_op(), multiplication_op()
```

## Two kinds of element

The structures are element-agnostic; elements come in two styles, matching discrete and continuous mathematics.

| | Discrete | Continuous |
|---|---|---|
| Examples | S₃, Z/4Z, F_p, R² (examples) | SO(2), SO(3), SU(2) = unit quaternions, the Heisenberg group; their Lie algebras |
| Element | subclass of `AlgebraicElement`: knows its structure (parent pointer), compared with `equals` | plain value (`double`, `linalg::Vector`, a matrix, `Quaternion`), compared to a tolerance |
| Group class | `FiniteGroup`: `inverse` and `equal` come from the element; algorithms list `elements()` | `LieGroup`: `exp`/`log` to a `LieAlgebra`; `equal` is `distance <= tolerance()` |

A finite group of plain values is fine too: `example::QuaternionGroup` (Q₈) is a `FiniteGroup` that overrides `inverse` and `equal`.

**What an element holds.** `AlgebraicElement` has no accessor for it. Each element type exposes its own: `residue()` for F_p and Z/4Z, `permutation()` for S₃, `x()`/`y()` or `data()` for vectors. Generic code goes through `equals()` and the structure's operations. The abstract element bases (`FieldElement`, `RingElement`, `GroupElement`, `VectorElement`) store nothing.

**Ownership.** An element's parent is the structure itself, held by `shared_ptr`.
- **How:** the example structures derive from `std::enable_shared_from_this`, and `self()` returns `shared_from_this()`. So they are created with `std::make_shared`, and an element keeps its structure alive, as `FiniteFieldElement kept = make_shared<FiniteField>(5)->element(2)` shows.
- **On the stack:** a structure there still has its modulus and operations, but asking it for elements throws `std::logic_error` (rather than `std::bad_weak_ptr`), with a message that says to use `make_shared`.
- **Before #43:** each structure handed out elements whose parent was a fresh copy of itself.

**Files.** The abstract classes are in `Field.hpp`, `FieldElement.hpp`, `Ring.hpp`, `RingElement.hpp`, `VectorSpace.hpp` and so on. Each example has its own header (`field/FiniteField.hpp`, `ring/IntegerMod4.hpp`, `vector/R2VectorSpace.hpp`, `vector/NumericVectorSpace.hpp`), so no header includes another that includes it back.

## Groups

- **`Group`** is what every group provides: `operation()`, `identity()`, `inverse(a)`, `equal(a, b)` and `compose(a, b)`.
- **Generic algorithms** in `group/GroupAlgorithms.hpp` use only that, so they work on any group: `power`, `commutator`, `conjugate`, and `check_group_axioms`, which the tests run on every group.
- **`FiniteGroup`** adds what needs the whole element list: `element_order`, `center` and `conjugacy_classes`. That is where Sₙ, cosets, quotients, group actions and Sylow theory will go.

## Finitely generated abelian groups

`group/AbelianGroup.hpp` proves the fundamental theorem by running it.
- **The model:** a group with n generators and a matrix of relations (row i says Σ a_ij g_j = 0) is ℤⁿ modulo the rows' span. Unimodular row and column operations over ℤ (swap, negate, add an integer multiple) change the presentation, but not the group.
- **Smith normal form:** `smith_normal_form` takes the matrix to diag(d₁, …, d_s, 0, …) with d₁ | d₂ | ⋯. Then the group is ⨁ ℤ/d_i ⊕ ℤ^(n − s); d_i = 1 is the trivial group and drops out.
  - **The loop:** take an entry of least size as pivot, and divide its row and column by it with remainder. A nonzero remainder is a smaller pivot, so the loop ends.
  - **Divisibility:** once the pivot's row and column are clear, an entry the pivot doesn't divide is added into its row and the loop runs again, which forces d_i | d_{i+1}.
  - **Uniqueness:** d₁⋯d_k is the gcd of the k × k minors, which is how `test_abelian` checks it.
- **`FinitelyGeneratedAbelianGroup`** stores only the isomorphism invariants: the free rank and the invariant factors.
  - **Isomorphism:** two groups are isomorphic exactly when these are equal, so `==` is isomorphism.
  - **Any cyclic orders** are normalised through the Smith form of their diagonal, so ℤ/2 ⊕ ℤ/3 becomes ℤ/6.
  - **Elementary divisors** split each d_i into prime powers, by the Chinese remainder theorem.
- **`structure_of(G)`** classifies a concrete finite abelian group: one generator per element, and one relation e_a + e_b − e_{ab} per pair, which is the multiplication table as a presentation.
- **`abelian_groups_of_order(n)`** lists every isomorphism type, one per choice of a partition of each prime's exponent.
- **`example::CyclicProduct`**, ℤ/n₁ × ⋯ × ℤ/n_k as a `FiniteGroup` of tuples, is the concrete model the theorem says every finite abelian group is isomorphic to.

## Lie theory

- **Lie algebras.** A `LieAlgebra` is a real vector space with a bracket. A concrete one gives only its bracket, dimension and coordinates; `add`, `scale`, `zero`, `basis` and `norm` follow from the coordinates.
  - **so(3)** is ℝ³ with the cross product.
  - **su(2)** is the pure quaternions, with [p, q] = pq − qp, which is twice the cross product.
  - **The Heisenberg algebra** has [X, Y] = Z.
- **Lie groups.** A `LieGroup` adds `exp` from its algebra (the tangent space at the identity), a `log` back, and a `distance`.

| Group | exp | log |
|---|---|---|
| SO(2) | the angle, mod 2π | the angle in (−π, π] |
| SO(3) | Rodrigues' formula, using Taylor series for small angles | via the rotation's quaternion, accurate up to π; at π either axis sign is valid and one is returned |
| SU(2) | cos\|v\| + sin\|v\| v/\|v\| | `atan2`; at −1 it returns πi |
| Heisenberg | exp(x, y, z) = (x, y, z + xy/2), exact because the algebra is nilpotent | the exact inverse |

- **Algorithms** in `lie/LieAlgorithms.hpp`:
  - `check_lie_axioms`: bilinearity, antisymmetry and Jacobi on samples.
  - `body_velocity`: log(c(t)⁻¹ c(t + h))/h, a curve's velocity moved back to the identity.
  - `integrate`: g ← g·exp(ω dt), with ω at the step's midpoint. The result stays in the group however long it runs, and it is exact for constant ω because t ↦ exp(tω) is a one-parameter subgroup. `example_rotation` compares it with integrating Euler angles near gimbal lock.
- **Structure** (`lie/LieAlgorithms.hpp`, `lie/DoubleCover.hpp`):
  - `bch`: the Baker–Campbell–Hausdorff series to order 4. On a nilpotent algebra (Heisenberg) order 2 is exact.
  - `LieGroup::adjoint`: Ad_g, exact in every group (R ω for SO(3), q v q⁻¹ for SU(2)). `numerical_adjoint` computes it from its definition, as a check.
  - `ad_matrix` and `adjoint_matrix`: the two adjoint representations, as matrices in the algebra's basis.
  - `killing` and `killing_form`: −2I on so(3), −8I on su(2) (its bracket is doubled), 0 on the Heisenberg algebra.
  - `is_homomorphism` and `kernel`: for any groups, so they also apply to finite ones (sign: S₃ → {±1}, kernel A₃).
  - `differential` and `is_lie_algebra_homomorphism`: the algebra side of a homomorphism.
  - `double_cover` (SU(2) → SO(3), kernel {±1}) and `double_cover_algebra` (v ↦ 2v): `example_adjoint` shows the lift of a 360° turn ending at −1.
- **Saving boilerplate:** `LieBracket` and `LieGroupProduct` wrap a function as an `AlgebraicOperation`, so a new algebra or group doesn't need its own operation class.

## Quaternions

`quaternion/Quaternion.hpp` is a value type: four doubles with the Hamilton product and the rotation operations. `quaternion/Quaternions.hpp` puts it into the hierarchy:
- `Quaternions` is a `Ring<Quaternions, Quaternion>` with an `inverse`: ℍ is a division ring, not a `Field`, because multiplication doesn't commute.
- `UnitQuaternions` is a `LieGroup` (SU(2)) with Lie algebra su(2): the 3-sphere, which covers the rotation group twice (q and -q). The finite subgroup Q₈ is `example::QuaternionGroup`.

The element type is a plain value, the continuous style above.

