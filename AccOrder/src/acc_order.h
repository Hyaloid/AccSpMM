#pragma once

// Copyright (c) 2025-2026 Haisha Zhao. All rights reserved.
// Licensed under the Non-Commercial Research and Evaluation License
// (see AccOrder/LICENSE). No commercial use, redistribution, modification,
// or closed-source incorporation without prior written permission.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <limits>
#include <vector>
#include "community_order.h"

// Reorders vertices on top of a community partition:
//   - Within each community, greedily places the vertex sharing the most common
//     neighbors (inside that community) with the previously placed vertex.
//   - Across communities, jumps to an adjacent unvisited community through the
//     vertex sharing the most common neighbors with the last placed vertex.
//
// Uses pre-sorted O(1)-amortized fallback community selection, intra-community
// adjacency lists, 2-hop counting for sparse communities, and bitset popcount
// intersection for dense communities.
class AccOrder {
 public:
  AccOrder(
    const community_order::AdjacencyList& adj,
    const std::vector<vint>& comm_of
  ):
    adj_(adj),
    v2comm_(comm_of),
    n_(static_cast<vint>(adj.size())),
    intra_adj_(n_),
    comm_alive_(n_, 0),
    comm_members_(n_),
    min_degree_(n_, std::numeric_limits<vint>::max()),
    cnt_(n_, 0),
    local_id_(n_, 0),
    bridge_pos_(n_, INVALID) {
    std::vector<vint> comm_ids;
    for (vint v = 0; v < n_; ++v) {
      const vint c = v2comm_[v];
      if (!comm_alive_[c]) {
        comm_alive_[c] = 1;
        comm_ids.push_back(c);
      }
      comm_members_[c].push_back(v);
      const vint d = degree(v);
      if (d < min_degree_[c]) min_degree_[c] = d;
    }
    remaining_comms_ = comm_ids.size();

    // Retain only intra-community edges for fast common-neighbor counting.
    for (vint v = 0; v < n_; ++v) {
      const vint c = v2comm_[v];
      auto& dst = intra_adj_[v];
      for (const auto& e : adj_[v]) {
        if (v2comm_[e.first] == c) dst.push_back(e.first);
      }
    }

    if (!comm_ids.empty()) {
      first_comm_ = *std::min_element(comm_ids.begin(), comm_ids.end());

      // Pre-sort communities by (min_degree ASC, comm_id DESC) for O(1) amortized pick_comm().
      pick_order_ = std::move(comm_ids);
      std::sort(pick_order_.begin(), pick_order_.end(), [this](vint a, vint b) {
        if (min_degree_[a] != min_degree_[b]) return min_degree_[a] < min_degree_[b];
        return a > b;
      });
    }
  }

  // Returns new2ori: res[new_id] = old_id.
  std::deque<vint> run() {
    std::deque<vint> res;
    if (remaining_comms_ == 0) return res;

    std::deque<vint> isolated;  // Singleton communities placed at the end (degree-1 first)

    // First community
    vint comm_id = first_comm_;
    mark_visited(comm_id);
    if (comm_members_[comm_id].size() == 1) {
      if (degree(comm_id) == 1) isolated.push_front(comm_id);
      else isolated.push_back(comm_id);
    } else {
      sort_comm(comm_id, comm_id, true, res);
    }
    vint last_vid = comm_id;

    while (remaining_comms_ > 0) {
      vint start_vid = 0;
      bool to_front = false;
      if (next_nbr_comm(last_vid, &comm_id, &start_vid)) {
        to_front = false;
      } else {
        comm_id = pick_comm();
        start_vid = comm_id;
        to_front = true;
      }

      mark_visited(comm_id);
      if (comm_members_[comm_id].size() == 1) {
        if (degree(comm_id) == 1) isolated.push_front(comm_id);
        else isolated.push_back(comm_id);
        last_vid = comm_id;
        continue;
      }
      sort_comm(comm_id, start_vid, to_front, res);
      last_vid = res.back();
    }

    res.insert(res.end(), isolated.begin(), isolated.end());
    return res;
  }

 private:
  static constexpr vint INVALID = std::numeric_limits<vint>::max();

  const community_order::AdjacencyList& adj_;
  const std::vector<vint>& v2comm_;
  vint n_ = 0;
  std::vector<std::vector<vint>> intra_adj_;
  std::vector<uint8_t> comm_alive_;
  std::vector<std::vector<vint>> comm_members_;
  std::vector<vint> min_degree_;
  std::vector<vint> pick_order_;
  size_t pick_cursor_ = 0;
  size_t remaining_comms_ = 0;
  vint first_comm_ = 0;

  // Reusable scratch buffers
  std::vector<vint> cnt_;
  std::vector<vint> touched_;
  std::vector<vint> local_id_;
  std::vector<vint> bridge_pos_;

  vint degree(vint v) const { return static_cast<vint>(adj_[v].size()); }

  void mark_visited(vint c) {
    comm_alive_[c] = 0;
    --remaining_comms_;
  }

  vint pick_comm() {
    while (!comm_alive_[pick_order_[pick_cursor_]]) {
      ++pick_cursor_;
    }
    return pick_order_[pick_cursor_];
  }

  // Greedily orders vertices inside `comm_id` starting from `start`.
  // If `to_front` is true, newly picked vertices are prepended (leaving `start` last);
  // otherwise they are appended in selection order.
  void sort_comm(vint comm_id, vint start, bool to_front, std::deque<vint>& res) {
    const auto& members = comm_members_[comm_id];
    const vint k = static_cast<vint>(members.size());

    size_t intra_edge_sum = 0;
    vint start_local = 0;
    for (vint i = 0; i < k; ++i) {
      const vint g = members[i];
      local_id_[g] = i;
      if (g == start) start_local = i;
      intra_edge_sum += intra_adj_[g].size();
    }

    std::deque<vint> chain{start};
    std::vector<uint8_t> alive(k, 1);
    alive[start_local] = 0;
    vint max_alive = k - 1;
    while (max_alive > 0 && !alive[max_alive]) --max_alive;

    // Dense community fast path: bitset + popcount intersection.
    const bool use_bitset = (k >= 64) && (intra_edge_sum * 8 >= static_cast<size_t>(k) * k);
    if (use_bitset) {
      const size_t words = (k + 63) / 64;
      std::vector<uint64_t> bits(static_cast<size_t>(k) * words, 0);
      for (vint i = 0; i < k; ++i) {
        uint64_t* row = bits.data() + static_cast<size_t>(i) * words;
        for (const vint nb : intra_adj_[members[i]]) {
          const vint j = local_id_[nb];
          row[j >> 6] |= (uint64_t(1) << (j & 63));
        }
      }

      std::vector<vint> rem;
      rem.reserve(k - 1);
      for (vint i = k; i-- > 0;) {
        if (alive[i]) rem.push_back(i);  // descending local_id preserves tie-breaking
      }

      vint cur = start_local;
      while (!rem.empty()) {
        const uint64_t* cur_bits = bits.data() + static_cast<size_t>(cur) * words;
        size_t best_pos = 0;
        vint max_cnt = 0;
        for (size_t idx = 0; idx < rem.size(); ++idx) {
          const vint cand = rem[idx];
          const uint64_t* cand_bits = bits.data() + static_cast<size_t>(cand) * words;
          vint c = 0;
          for (size_t w = 0; w < words; ++w) {
            c += static_cast<vint>(__builtin_popcountll(cur_bits[w] & cand_bits[w]));
          }
          if (idx == 0 || c > max_cnt) {
            max_cnt = c;
            best_pos = idx;
          }
        }
        cur = rem[best_pos];
        rem.erase(rem.begin() + static_cast<ptrdiff_t>(best_pos));
        if (to_front) chain.push_front(members[cur]);
        else chain.push_back(members[cur]);
      }
    } else {
      // Sparse community fast path: 2-hop accumulation on local intra-community adjacency.
      std::vector<std::vector<vint>> local_adj(k);
      for (vint i = 0; i < k; ++i) {
        const auto& src = intra_adj_[members[i]];
        auto& dst = local_adj[i];
        dst.reserve(src.size());
        for (const vint nb : src) dst.push_back(local_id_[nb]);
      }

      std::vector<vint> lcnt(k, 0);
      std::vector<vint> ltouched;
      ltouched.reserve(k);

      vint cur = start_local;
      for (vint step = 1; step < k; ++step) {
        ltouched.clear();
        for (const vint w : local_adj[cur]) {
          for (const vint v : local_adj[w]) {
            if (!alive[v]) continue;
            if (lcnt[v] == 0) ltouched.push_back(v);
            ++lcnt[v];
          }
        }

        vint best = max_alive;
        if (!ltouched.empty()) {
          vint max_c = 0;
          best = 0;
          for (const vint v : ltouched) {
            const vint c = lcnt[v];
            if (c > max_c || (c == max_c && v > best)) {
              max_c = c;
              best = v;
            }
            lcnt[v] = 0;
          }
        }

        alive[best] = 0;
        while (max_alive > 0 && !alive[max_alive]) --max_alive;
        if (to_front) chain.push_front(members[best]);
        else chain.push_back(members[best]);
        cur = best;
      }
    }

    res.insert(res.end(), chain.begin(), chain.end());
  }

  // Searches unvisited communities adjacent to `last_vid` for the vertex sharing
  // the most common neighbors with `last_vid`.
  bool next_nbr_comm(vint last_vid, vint* comm_id, vint* start_vid) {
    const vint last_comm = v2comm_[last_vid];
    std::vector<vint> adj_comms;
    std::vector<std::vector<vint>> bridge_nbrs;

    for (const auto& nbr : adj_[last_vid]) {
      const vint w = nbr.first;
      const vint c = v2comm_[w];
      if (c == last_comm || !comm_alive_[c]) continue;
      vint pos = bridge_pos_[c];
      if (pos == INVALID) {
        pos = static_cast<vint>(adj_comms.size());
        bridge_pos_[c] = pos;
        adj_comms.push_back(c);
        bridge_nbrs.emplace_back();
      }
      bridge_nbrs[pos].push_back(w);
    }

    if (adj_comms.empty()) return false;

    bool found = false;
    vint best_comm_cnt = 0;
    for (size_t i = 0; i < adj_comms.size(); ++i) {
      const vint c = adj_comms[i];
      bridge_pos_[c] = INVALID;

      touched_.clear();
      for (const vint w : bridge_nbrs[i]) {
        for (const vint v : intra_adj_[w]) {
          if (cnt_[v] == 0) touched_.push_back(v);
          ++cnt_[v];
        }
      }

      vint max_c = 0;
      vint best_v = comm_members_[c].back();
      if (!touched_.empty()) {
        best_v = 0;
        for (const vint v : touched_) {
          const vint cv = cnt_[v];
          if (cv > max_c || (cv == max_c && v > best_v)) {
            max_c = cv;
            best_v = v;
          }
          cnt_[v] = 0;
        }
      }

      if (!found || max_c > best_comm_cnt) {
        found = true;
        best_comm_cnt = max_c;
        *comm_id = c;
        *start_vid = best_v;
      }
    }
    return true;
  }
};

inline std::deque<vint> reorder_vertices(
  const community_order::AdjacencyList& adj,
  const community_order::Dendrogram& dendro
) {
  return AccOrder(adj, dendro.comm_of).run();
}
