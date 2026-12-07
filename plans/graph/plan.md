# graph plan

_Last updated 2026-11-29 · status: **early** · scope beyond the fixes is *proposed*_

Graph theory: graphs as vertices and edges, their traversal, connectivity, paths, trees and colourings, and their link to linear algebra through adjacency and Laplacian matrices.

## Status

- `graph.hpp`: `Graph` (simple, undirected, unweighted), stored as an adjacency list only. `add_vertex`, `add_edge`, `has_edge`, `neighbors`, `adjacency_matrix` (built on request), `bfs`, `dfs`, `connected_components`, `is_connected`, `has_cycle`, `is_tree`.
- Invalid vertices throw `std::out_of_range`, and self-loops `std::invalid_argument`.
- Tests: `test_graph`. Example: `example_graph`.

**Known limits**
- `has_edge` (and so `add_edge`) is linear in the degree of the vertex.

## Roadmap

- [x] **1. One representation.** `GraphNode` and its dangling pointers are gone.
- [x] **2. Traversal and structure.** BFS, DFS (iterative), components, cycle detection, `is_tree`.
- [ ] **3. Variants** *(proposed)*: directed graphs and weighted edges, as a template parameter or separate classes (decision below). Topological sort and strongly connected components for directed graphs.
- [ ] **4. Algorithms** *(proposed)*:
  - Shortest paths: BFS (unweighted), Dijkstra, Bellman–Ford (with negative-cycle detection), Floyd–Warshall.
  - Minimum spanning tree: Kruskal (with a union-find) and Prim.
  - Bipartiteness, greedy colouring.
  - Euler paths and circuits.
- [ ] **5. Spectral view** *(proposed)*: adjacency and Laplacian matrices as `linalg::Matrix`; the spanning-tree count via Kirchhoff's matrix-tree theorem (a determinant: `linalg::determinant`); spectra from `linalg::symmetric_eigen` (both exist now).

## Performance

- A compressed sparse row (CSR) layout for large, static graphs: cache-friendly traversal. Benchmark BFS on CSR against the adjacency list.
- Parallel BFS (level-synchronous) as an experiment for large graphs.

## Connections

- **Needs:** [linalg](../linalg/plan.md) (matrices, determinants, eigenvalues), [combinatorics](../combinatorics/plan.md) (counting).
- **Offers:** examples of matrices for [linalg](../linalg/plan.md) benchmarks; graphs of groups (Cayley graphs) for [abstract_algebra](../abstract_algebra/plan.md).

## Decisions needed

- **Directed/weighted design:** one `Graph<Directed, Weight>` template, or separate classes?
- **Adjacency matrix:** built on request today; should it return a `linalg::Matrix` instead?
- **Vertex labels:** indices only (as now), or arbitrary vertex values?
