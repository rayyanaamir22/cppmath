# category plan

_Last updated 2026-11-29 · status: **early** · exploratory_

Category theory on top of [core](../core/plan.md): core's signatures, substitution and interpretations are already categorical, and this module makes that explicit and testable.

How it is built: [docs/architecture/category.md](../../docs/architecture/category.md).

## Status

- `category/syntactic.hpp`: `Context` (object), `Morphism`, `identity`, `compose`, finite products (`product`, `first`, `second`, `pair`), and `evaluate`, the functor an interpretation induces.
- `test_category`: category laws, functor laws (in exact arithmetic) and the universal property of products, on random morphisms.

## Roadmap

- [x] **1. The syntactic category** of a signature, with products and evaluation as a functor.
- [ ] **2. A general `Category` interface** *(proposed)*, once a second instance exists to generalise from: finite sets and functions, or a group as a one-object category (with [abstract_algebra](../abstract_algebra/plan.md)).
- [ ] **3. Functors and natural transformations** *(proposed)* as objects that can be composed; homomorphisms between interpretations are the natural transformations between the functors of item 1.
- [ ] **4. Equations** *(proposed)*: morphisms up to the laws of a theory (`x + y = y + x`), not just up to renaming.

## Connections

- **Needs:** [core](../core/plan.md).
- **Offers:** a home for structure-preserving maps in [abstract_algebra](../abstract_algebra/plan.md).

## Decisions needed

- **Generality:** templates over object and morphism types, or virtual interfaces like abstract_algebra's?
