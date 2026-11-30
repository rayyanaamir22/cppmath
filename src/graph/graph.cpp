/**
 * @file graph.cpp
 * @brief Graph algorithms implementation.
 */
#include "cppmath/graph/graph.hpp"
#include <algorithm>
#include <queue>
#include <stdexcept>
#include <string>

namespace cppmath {
namespace graph {

void Graph::check_vertex(std::size_t v) const {
    if (v >= m_adj_list.size()) throw std::out_of_range("Graph: vertex " + std::to_string(v) + " does not exist");
}

std::size_t Graph::add_vertex() {
    m_adj_list.emplace_back();
    return m_adj_list.size() - 1;
}

void Graph::add_edge(std::size_t u, std::size_t v) {
    check_vertex(u);
    check_vertex(v);
    if (u == v) throw std::invalid_argument("Graph: self-loops are not allowed (vertex " + std::to_string(u) + ")");
    if (has_edge(u, v)) return;
    m_adj_list[u].push_back(v);
    m_adj_list[v].push_back(u);
    ++m_edges;
}

bool Graph::has_edge(std::size_t u, std::size_t v) const {
    check_vertex(u);
    check_vertex(v);
    return std::find(m_adj_list[u].begin(), m_adj_list[u].end(), v) != m_adj_list[u].end();
}

const std::vector<std::size_t>& Graph::neighbors(std::size_t v) const {
    check_vertex(v);
    return m_adj_list[v];
}

std::vector<std::vector<bool>> Graph::adjacency_matrix() const {
    std::vector<std::vector<bool>> matrix(num_vertices(), std::vector<bool>(num_vertices(), false));
    for (std::size_t u = 0; u < num_vertices(); ++u)
        for (std::size_t v : m_adj_list[u]) matrix[u][v] = true;
    return matrix;
}

std::vector<std::size_t> Graph::bfs(std::size_t start) const {
    check_vertex(start);
    std::vector<bool> seen(num_vertices(), false);
    std::vector<std::size_t> order;
    std::queue<std::size_t> frontier;
    seen[start] = true;
    frontier.push(start);
    while (!frontier.empty()) {
        const std::size_t u = frontier.front();
        frontier.pop();
        order.push_back(u);
        for (std::size_t v : m_adj_list[u]) {
            if (seen[v]) continue;
            seen[v] = true;  // marked when queued, so nothing is queued twice
            frontier.push(v);
        }
    }
    return order;
}

std::vector<std::size_t> Graph::dfs(std::size_t start) const {
    check_vertex(start);
    // An explicit stack rather than recursion, so a long path can't overflow the call stack.
    std::vector<bool> seen(num_vertices(), false);
    std::vector<std::size_t> order, stack{start};
    while (!stack.empty()) {
        const std::size_t u = stack.back();
        stack.pop_back();
        if (seen[u]) continue;  // a vertex may be pushed several times; the first visit counts
        seen[u] = true;
        order.push_back(u);
        // Pushed in reverse, so the first neighbour is on top and visited next, as recursion would.
        for (auto it = m_adj_list[u].rbegin(); it != m_adj_list[u].rend(); ++it)
            if (!seen[*it]) stack.push_back(*it);
    }
    return order;
}

std::vector<std::vector<std::size_t>> Graph::connected_components() const {
    std::vector<bool> placed(num_vertices(), false);
    std::vector<std::vector<std::size_t>> components;
    for (std::size_t v = 0; v < num_vertices(); ++v) {
        if (placed[v]) continue;
        // Like bfs(v), but sharing `placed` between components keeps the whole pass O(V + E).
        std::vector<std::size_t> component{v};
        placed[v] = true;
        for (std::size_t i = 0; i < component.size(); ++i)
            for (std::size_t w : m_adj_list[component[i]])
                if (!placed[w]) {
                    placed[w] = true;
                    component.push_back(w);
                }
        std::sort(component.begin(), component.end());
        components.push_back(std::move(component));
    }
    return components;
}

bool Graph::is_connected() const {
    return num_vertices() > 0 && bfs(0).size() == num_vertices();
}

bool Graph::has_cycle() const {
    // An acyclic graph (a forest) with c components has exactly V - c edges; any more close a cycle.
    return m_edges + connected_components().size() > num_vertices();
}

bool Graph::is_tree() const {
    return is_connected() && m_edges == num_vertices() - 1;
}

} // namespace graph
} // namespace cppmath
