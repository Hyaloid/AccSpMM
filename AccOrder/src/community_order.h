#pragma once

// Copyright (c) 2025-2026 Haisha Zhao. All rights reserved.
// Licensed under the Non-Commercial Research and Evaluation License
// (see AccOrder/LICENSE). No commercial use, redistribution, modification,
// or closed-source incorporation without prior written permission.

// Standalone sequential re-implementation of degree-ordered greedy modularity
// agglomeration and dendrogram DFS ordering based on:
//   J. Arai, H. Shiokawa, T. Yamamuro, M. Onizuka, and S. Iwamura,
//   "Rabbit Order: Just-in-Time Parallel Reordering for Fast Graph Analysis,"
//   IEEE IPDPS 2016.
//
// This is an independent implementation written from scratch in standard C++17
// with no third-party dependencies.

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>
#include "class.h"

namespace community_order {

using WeightedEdge = std::pair<vint, float>;
using AdjacencyList = std::vector<std::vector<WeightedEdge>>;

// Builds a simple undirected weighted adjacency list directly from a COO matrix.
// Self-loops are removed; edges are symmetrized and parallel edges are summed.
template <class dataType>
AdjacencyList build_undirected_graph(const COO<dataType>& coo) {
    vint n = static_cast<vint>(std::max(coo.rows, coo.cols));
    for (int i = 0; i < coo.nnz; ++i) {
        const vint r = static_cast<vint>(coo.row[i]);
        const vint c = static_cast<vint>(coo.col[i]);
        if (r >= n) n = r + 1;
        if (c >= n) n = c + 1;
    }

    std::vector<vint> deg(n, 0);
    for (int i = 0; i < coo.nnz; ++i) {
        if (coo.row[i] != coo.col[i]) {
            ++deg[static_cast<vint>(coo.row[i])];
            ++deg[static_cast<vint>(coo.col[i])];
        }
    }

    std::vector<std::vector<vint>> raw(n);
    for (vint u = 0; u < n; ++u) {
        raw[u].reserve(deg[u]);
    }
    for (int i = 0; i < coo.nnz; ++i) {
        const vint r = static_cast<vint>(coo.row[i]);
        const vint c = static_cast<vint>(coo.col[i]);
        if (r != c) {
            raw[r].push_back(c);
            raw[c].push_back(r);
        }
    }

    AdjacencyList adj(n);
    for (vint u = 0; u < n; ++u) {
        auto& nbrs = raw[u];
        if (nbrs.empty()) continue;
        std::sort(nbrs.begin(), nbrs.end());
        adj[u].reserve(nbrs.size());
        for (size_t i = 0; i < nbrs.size();) {
            size_t j = i + 1;
            while (j < nbrs.size() && nbrs[j] == nbrs[i]) ++j;
            adj[u].emplace_back(nbrs[i], static_cast<float>(j - i));
            i = j;
        }
        adj[u].shrink_to_fit();
        std::vector<vint>().swap(nbrs);
    }
    return adj;
}

struct Dendrogram {
    vint num_vertices = 0;
    std::vector<vint> roots;                  // Top-level community roots
    std::vector<vint> comm_of;                // Final top-level community ID per vertex
    std::vector<std::vector<vint>> children;  // Merge tree children per vertex
};

// Runs sequential degree-ordered greedy modularity agglomeration.
inline Dendrogram detect_communities(const AdjacencyList& adj) {
    const vint n = static_cast<vint>(adj.size());
    Dendrogram dendro;
    dendro.num_vertices = n;
    dendro.comm_of.resize(n);
    dendro.children.resize(n);
    if (n == 0) return dendro;

    std::vector<double> strength(n, 0.0);
    double total_weight = 0.0;
    for (vint v = 0; v < n; ++v) {
        double s = 0.0;
        for (const auto& e : adj[v]) {
            s += static_cast<double>(e.second);
        }
        strength[v] = s;
        total_weight += s;
    }

    if (total_weight <= 0.0) {
        dendro.roots.resize(n);
        std::iota(dendro.roots.begin(), dendro.roots.end(), 0);
        std::iota(dendro.comm_of.begin(), dendro.comm_of.end(), 0);
        return dendro;
    }

    // Order vertices by ascending unweighted degree.
    std::vector<std::pair<vint, vint>> order(n);
    for (vint v = 0; v < n; ++v) {
        order[v] = {v, static_cast<vint>(adj[v].size())};
    }
    std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) {
        return a.second < b.second;
    });

    // Union-Find parent array for O(alpha(n)) current-root lookup.
    std::vector<vint> uf_parent(n);
    std::iota(uf_parent.begin(), uf_parent.end(), 0);
    auto find_root = [&uf_parent](vint x) {
        vint r = x;
        while (uf_parent[r] != r) r = uf_parent[r];
        while (uf_parent[x] != r) {
            const vint next = uf_parent[x];
            uf_parent[x] = r;
            x = next;
        }
        return r;
    };

    // Per-community working edge list (lazily aggregated when the vertex is visited).
    std::vector<std::vector<WeightedEdge>> comm_edges(n);
    for (vint v = 0; v < n; ++v) {
        comm_edges[v] = adj[v];
    }

    std::vector<uint8_t> visited(n, 0);
    std::vector<double> acc(n, 0.0);
    std::vector<vint> touched;
    touched.reserve(256);

    for (const auto& item : order) {
        const vint v = item.first;
        visited[v] = 1;
        touched.clear();

        auto accumulate_edges = [&](const std::vector<WeightedEdge>& edges) {
            for (const auto& e : edges) {
                const vint r = find_root(e.first);
                if (r == v) continue;
                if (acc[r] == 0.0) touched.push_back(r);
                acc[r] += static_cast<double>(e.second);
            }
        };

        accumulate_edges(comm_edges[v]);
        std::vector<WeightedEdge>().swap(comm_edges[v]);

        for (const vint c : dendro.children[v]) {
            accumulate_edges(comm_edges[c]);
            std::vector<WeightedEdge>().swap(comm_edges[c]);
        }
        std::sort(touched.begin(), touched.end());

        // Choose neighbor community maximizing modularity gain:
        //   Delta Q ~ w(v, r) - (k_v * k_r) / (2m)
        const double kv = strength[v];
        double best_gain = 0.0;
        vint best = v;
        for (const vint r : touched) {
            const double gain = acc[r] - (kv * strength[r]) / total_weight;
            if (gain > best_gain) {
                best_gain = gain;
                best = r;
            }
        }

        if (best != v) {
            uf_parent[v] = best;
            dendro.children[best].push_back(v);
            strength[best] += kv;

            if (!visited[best]) {
                comm_edges[v].reserve(touched.size());
                for (const vint r : touched) {
                    comm_edges[v].emplace_back(r, static_cast<float>(acc[r]));
                }
            }
        } else {
            dendro.roots.push_back(v);
        }

        for (const vint r : touched) {
            acc[r] = 0.0;
        }
    }

    for (vint v = 0; v < n; ++v) {
        dendro.comm_of[v] = find_root(v);
    }

    return dendro;
}

// Generates an ori2new permutation (ori2new[old_id] = new_id) via iterative
// post-order DFS over the merge dendrogram (visiting later-merged subtrees
// before earlier-merged siblings and the parent last, keeping each parent
// adjacent to its earliest merge partner).
inline std::vector<vint> compute_dendrogram_perm(const Dendrogram& dendro) {
    const vint n = dendro.num_vertices;
    std::vector<vint> ori2new(n, 0);
    std::vector<std::pair<vint, bool>> stack;
    stack.reserve(static_cast<size_t>(n) * 2);

    vint next_id = 0;
    for (const vint root : dendro.roots) {
        stack.emplace_back(root, false);
        while (!stack.empty()) {
            const auto [u, expanded] = stack.back();
            stack.pop_back();
            if (expanded) {
                ori2new[u] = next_id++;
            } else {
                stack.emplace_back(u, true);
                for (const vint c : dendro.children[u]) {
                    stack.emplace_back(c, false);
                }
            }
        }
    }
    return ori2new;
}

}  // namespace community_order
