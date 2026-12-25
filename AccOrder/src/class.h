#pragma once

// Copyright (c) 2025-2026 Haisha Zhao. All rights reserved.
// Licensed under the Non-Commercial Research and Evaluation License
// (see AccOrder/LICENSE). No commercial use, redistribution, modification,
// or closed-source incorporation without prior written permission.

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <vector>

#define ROW_WINDOW 16
#define COL_WINDOW 8

using vint = uint32_t;

template <class dataType>
struct COO {
    int rows = 0, cols = 0, nnz = 0;
    std::vector<int>      row, col;
    std::vector<dataType> data;

    void show() const {
        printf("Matrix in COO format, Row: %d, Col: %d, NNZ: %d\n", rows, cols, nnz);
        for (int i = 0; i < nnz; ++i) {
            std::cout << "row = " << row[i] << ", col = " << col[i] << ", data = " << data[i] << '\n';
        }
    }

    // Returns true if entries are strictly sorted by (row, col) with no duplicates.
    bool is_sorted_matrix() const {
        for (int i = 0; i + 1 < nnz; ++i) {
            if (row[i] > row[i + 1] || (row[i] == row[i + 1] && col[i] >= col[i + 1])) {
                return false;
            }
        }
        return true;
    }

    // Sorts nonzeros in ascending (row, col) order.
    bool sort_matrix() {
        std::vector<int> perm(nnz);
        std::iota(perm.begin(), perm.end(), 0);
        std::sort(perm.begin(), perm.end(), [this](int a, int b) {
            return row[a] != row[b] ? row[a] < row[b] : col[a] < col[b];
        });

        std::vector<int>      new_row(nnz), new_col(nnz);
        std::vector<dataType> new_data(nnz);
        for (int i = 0; i < nnz; ++i) {
            new_row[i]  = row[perm[i]];
            new_col[i]  = col[perm[i]];
            new_data[i] = data[perm[i]];
        }
        row.swap(new_row);
        col.swap(new_col);
        data.swap(new_data);
        return is_sorted_matrix();
    }

    // Counts m x n Tensor Core blocks: every m rows form a row window, and every n
    // non-empty columns within a window form one block (a trailing partial group of
    // fewer than n columns also counts as one block). Also counts blocks with
    // at least base_nnz nonzeros.
    int cnt_mxn(int m = ROW_WINDOW, int n = COL_WINDOW, int base_nnz = 16) {
        std::cout << "is sorted mtx: " << sort_matrix() << std::endl;

        int tc_blocks = 0, dense_blocks = 0;
        std::vector<int> win_cols;
        for (int i = 0; i < nnz;) {
            const int win = row[i] / m;
            win_cols.clear();
            for (; i < nnz && row[i] / m == win; ++i) {
                win_cols.push_back(col[i]);
            }
            std::sort(win_cols.begin(), win_cols.end());

            int cnt_cols = 0, cnt_blk_nnz = 0;
            for (size_t j = 0; j < win_cols.size();) {
                size_t k = j;
                while (k < win_cols.size() && win_cols[k] == win_cols[j]) ++k;
                ++cnt_cols;
                cnt_blk_nnz += static_cast<int>(k - j);
                j = k;
                if (cnt_cols == n || j == win_cols.size()) {
                    ++tc_blocks;
                    if (cnt_blk_nnz >= base_nnz) ++dense_blocks;
                    cnt_cols = 0;
                    cnt_blk_nnz = 0;
                }
            }
        }

        const double ratio = tc_blocks ? 100.0 * dense_blocks / tc_blocks : 0.0;
        std::cout << "num of tc_blocks: " << tc_blocks << std::endl;
        std::cout << ">=" << base_nnz << " nnz: " << dense_blocks
                  << " (" << std::fixed << std::setprecision(2) << ratio << "%)" << std::endl;
        return tc_blocks;
    }

    // Remaps row and column indices using ori2new[old_id] = new_id.
    template <class Perm>
    void remap_vertex(const Perm& ori2new) {
        for (int i = 0; i < nnz; ++i) {
            row[i] = static_cast<int>(ori2new[row[i]]);
            col[i] = static_cast<int>(ori2new[col[i]]);
        }
    }
};
