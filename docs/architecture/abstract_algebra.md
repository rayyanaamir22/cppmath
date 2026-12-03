# Abstract Algebra Class Architecture

This diagram illustrates the actual class architecture of the abstract algebra module in cppmath, based on the C++ code. Each algebraic structure (e.g., Group, Ring, Field, VectorSpace, Lie) is a template class inheriting from a common base, and each has a corresponding element type. Operations are abstracted via the AlgebraicOperation class.

---

```mermaid
classDiagram
    class AlgebraicStructure~ElementType~
    class Group~Derived, ElementType~
    class Ring~Derived, ElementType~
    class Field~Derived, ElementType~
    class VectorSpace~Derived, ElementType, ScalarType~
    class Lie

    class AlgebraicElement~Derived, StructureType~
    class GroupElement~Derived, StructureType~
    class RingElement~Derived, StructureType~
    class FieldElement~Derived, StructureType~
    class VectorElement~Derived, StructureType~
    class LieElement

    class AlgebraicOperation~ElementType, StructureType~

    AlgebraicStructure <|-- Group
    AlgebraicStructure <|-- Ring
    AlgebraicStructure <|-- Field
    AlgebraicStructure <|-- VectorSpace
    AlgebraicStructure <|-- Lie

    AlgebraicElement <|-- GroupElement
    AlgebraicElement <|-- RingElement
    AlgebraicElement <|-- FieldElement
    AlgebraicElement <|-- VectorElement
    AlgebraicElement <|-- LieElement

    Group o-- AlgebraicOperation : "operation()"
    Ring o-- AlgebraicOperation : "addition_op(), multiplication_op()"
    Field o-- AlgebraicOperation : "addition_op(), multiplication_op()"
    VectorSpace o-- AlgebraicOperation : "addition_op(), scalar_multiplication_op()"
```

---

**Explanation:**
- `AlgebraicStructure` is the root template for all algebraic structures.
- `Group`, `Ring`, `Field`, `VectorSpace`, and `Lie` are all direct children of `AlgebraicStructure`.
- `AlgebraicElement` is the root for all element types, with each structure having a corresponding element type inheriting from it.
- `AlgebraicOperation` is a template for operations (e.g., addition, multiplication, group operation) and is used by the structures to define their core operations.
- There are no separate "finite" base classes; concrete implementations (like `FiniteField`) are specific classes, not part of the abstract hierarchy.

This modular design allows for extensibility and code reuse across different algebraic structures, with operations abstracted and injected as needed.

## Quaternions

`quaternion/Quaternion.hpp` is a value type: four doubles with the Hamilton product and the rotation operations. `quaternion/Quaternions.hpp` puts it into the hierarchy:
- `Quaternions` is a `Ring<Quaternions, Quaternion>` with an `inverse`: ℍ is a division ring, not a `Field`, because multiplication doesn't commute.
- `UnitQuaternions` is a `Group<UnitQuaternions, Quaternion>`: the 3-sphere, which covers the rotation group twice (q and -q).

Unlike the example structures, the element type isn't an `AlgebraicElement` subclass. A quaternion is fully described by its coefficients, so it needs neither a parent pointer nor an integer `value()`, and arithmetic stays cheap enough for rotations. The structure templates accept any element type, so nothing else had to change.

