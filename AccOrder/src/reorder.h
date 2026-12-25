#pragma once

// Copyright (c) 2025-2026 Haisha Zhao. All rights reserved.
// Licensed under the Non-Commercial Research and Evaluation License
// (see AccOrder/LICENSE). No commercial use, redistribution, modification,
// or closed-source incorporation without prior written permission.

#include <cstdint>
#include <vector>

using vint = uint32_t;

// Converts a new2ori ordering (new2ori[new_id] = old_id) into its inverse
// ori2new mapping (ori2new[old_id] = new_id).
template <class Container>
std::vector<vint> handle_vertex_remap(const Container& new2ori) {
    std::vector<vint> ori2new(new2ori.size());
    for (vint i = 0; i < ori2new.size(); ++i) {
        ori2new[new2ori[i]] = i;
    }
    return ori2new;
}
