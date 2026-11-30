#pragma once
#include <cstddef>
#include <vector>

/**
 * @brief Graph algorithms and data structures.
 */
namespace cppmath {
namespace graph {

/**
 * @brief A simple graph: undirected, unweighted, no self-loops, no repeated edges.
 *
 * Vertices are the indices 0..num_vertices()-1 and are never removed. The adjacency
 * list is the only representation stored; the adjacency matrix is built on request.
 * Invariant: the list is symmetric (v is listed under u exactly when u is listed under v).
 */
class Graph {
public:
    /** @brief Constructs an empty graph. */
    Graph() = default;

    /**
     * @brief Adds a new vertex to the graph.
     * @return The index of the newly added vertex.
     */
    std::size_t add_vertex();

    /**
     * @brief Adds an undirected edge between vertices u and v. Adding an existing edge changes nothing.
     * @throws std::out_of_range if either vertex does not exist.
     * @throws std::invalid_argument if u == v (a simple graph has no self-loops).
     */
    void add_edge(std::size_t u, std::size_t v);

    /** @brief Whether u and v are joined by an edge. @throws std::out_of_range if either vertex does not exist. */
    bool has_edge(std::size_t u, std::size_t v) const;

    /**
     * @brief The neighbours of vertex v, in the order their edges were added.
     *
     * The reference is valid until the next `add_vertex` or `add_edge`.
     * @throws std::out_of_range if v does not exist.
     */
    const std::vector<std::size_t>& neighbors(std::size_t v) const;

    /// Number of vertices.
    std::size_t num_vertices() const { return m_adj_list.size(); }
    /// Number of edges.
    std::size_t num_edges() const { return m_edges; }

    /** @brief The adjacency matrix, built from the list on each call (O(V^2) time and memory). */
    std::vector<std::vector<bool>> adjacency_matrix() const;

    /// The adjacency list: entry v holds the neighbours of v.
    const std::vector<std::vector<std::size_t>>& adjacency_list() const { return m_adj_list; }

    /**
     * @brief Vertices reachable from `start`, in breadth-first order (nearest first).
     * @throws std::out_of_range if `start` does not exist.
     */
    std::vector<std::size_t> bfs(std::size_t start) const;

    /**
     * @brief Vertices reachable from `start`, in depth-first preorder (neighbours in insertion order).
     * @throws std::out_of_range if `start` does not exist.
     */
    std::vector<std::size_t> dfs(std::size_t start) const;

    /** @brief The connected components, each a sorted list of vertices, ordered by smallest vertex. */
    std::vector<std::vector<std::size_t>> connected_components() const;

    /** @brief Whether every two vertices are joined by a path. The empty graph is not considered connected. */
    bool is_connected() const;

    /** @brief Whether the graph contains a cycle. */
    bool has_cycle() const;

    /** @brief Whether the graph is a tree (connected and acyclic). The empty graph is not; a single vertex is. */
    bool is_tree() const;

private:
    void check_vertex(std::size_t v) const;

    std::vector<std::vector<std::size_t>> m_adj_list;
    std::size_t m_edges = 0;
};

} // namespace graph
} // namespace cppmath
