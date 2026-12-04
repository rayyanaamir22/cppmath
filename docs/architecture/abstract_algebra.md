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

## Groups

- **`Group`** is what every group provides: `operation()`, `identity()`, `inverse(a)`, `equal(a, b)` and `compose(a, b)`.
- **Generic algorithms** in `group/GroupAlgorithms.hpp` use only that, so they work on any group: `power`, `commutator`, `conjugate`, and `check_group_axioms`, which the tests run on every group.
- **`FiniteGroup`** adds what needs the whole element list: `element_order`, `center` and `conjugacy_classes`. That is where Sₙ, cosets, quotients, group actions and Sylow theory will go.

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
- **Saving boilerplate:** `LieBracket` and `LieGroupProduct` wrap a function as an `AlgebraicOperation`, so a new algebra or group doesn't need its own operation class.

## Quaternions

`quaternion/Quaternion.hpp` is a value type: four doubles with the Hamilton product and the rotation operations. `quaternion/Quaternions.hpp` puts it into the hierarchy:
- `Quaternions` is a `Ring<Quaternions, Quaternion>` with an `inverse`: ℍ is a division ring, not a `Field`, because multiplication doesn't commute.
- `UnitQuaternions` is a `LieGroup` (SU(2)) with Lie algebra su(2): the 3-sphere, which covers the rotation group twice (q and -q). The finite subgroup Q₈ is `example::QuaternionGroup`.

The element type is a plain value, the continuous style above.

