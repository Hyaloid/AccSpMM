// Copyright (c) 2025-2026 Haisha Zhao. All rights reserved.
// Licensed under the Non-Commercial Research and Evaluation License
// (see AccOrder/LICENSE). No commercial use, redistribution, modification,
// or closed-source incorporation without prior written permission.

#include <sys/stat.h>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include "community_order.h"
#include "load_data.h"
#include "acc_order.h"
#include "reorder.h"

static std::string base_name(const std::string& path) {
    const size_t pos = path.find_last_of('/');
    return pos == std::string::npos ? path : path.substr(pos + 1);
}

// Scoped redirection of std::cout to another output stream.
class CoutRedirect {
 public:
    explicit CoutRedirect(std::ostream& os) : original_(std::cout.rdbuf(os.rdbuf())) {}
    ~CoutRedirect() { std::cout.rdbuf(original_); }
 private:
    std::streambuf* original_;
};

template <class Container>
void write_order(const char* filename, const Container& new2ori) {
    std::ofstream file(filename);
    if (!file) {
        perror("Error opening output order file");
        return;
    }
    for (const vint v : new2ori) {
        file << v << '\n';
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <matrix.mtx>\n";
        return 1;
    }
    const char* filename = argv[1];

    // Ensure ./log exists.
    mkdir("./log", 0755);
    const std::string log_name = "./log/" + base_name(filename) + ".log";
    std::ofstream logfile(log_name, std::ios::app);
    if (!logfile) {
        std::cerr << "Error opening log file: " << log_name << std::endl;
        return 1;
    }

    printf("\n===%s===\n\n", filename);
    {
        CoutRedirect redirect(logfile);
        std::cout << "===" << filename << "===\n\n";

        COO<MAT_VAL_TYPE> coo_ori;
        if (read_from_mtx<MAT_VAL_TYPE>(filename, &coo_ori) != SUCCESS) {
            std::cerr << "Failed to read " << filename << std::endl;
            return 1;
        }
        COO<MAT_VAL_TYPE> coo_comm = coo_ori, coo_accorder = coo_ori;

        std::cout << "=== ORIGINAL MTX ===" << std::endl;
        coo_ori.cnt_mxn(ROW_WINDOW, COL_WINDOW);
        std::cout << "--------------------" << std::endl;

        const auto adj = community_order::build_undirected_graph(coo_ori);

        // Stage 1: Degree-ordered modularity community detection
        const auto t0 = std::chrono::steady_clock::now();
        const auto dendro = community_order::detect_communities(adj);
        const auto t1 = std::chrono::steady_clock::now();
        const auto comm_perm = community_order::compute_dendrogram_perm(dendro);
        const auto t2 = std::chrono::steady_clock::now();
        const double detect_sec = std::chrono::duration<double>(t1 - t0).count();
        const double comm_total_sec = std::chrono::duration<double>(t2 - t0).count();
        std::cerr << "Community detection [sec]: "
                  << std::fixed << std::setprecision(4) << detect_sec << std::endl;
        std::cerr << "Community dendrogram ordering (total) [sec]: "
                  << std::fixed << std::setprecision(4) << comm_total_sec << std::endl;

        std::cout << "=== COMMUNITY ORDER MTX ===" << std::endl;
        coo_comm.remap_vertex(comm_perm);
        coo_comm.cnt_mxn(ROW_WINDOW, COL_WINDOW);
        std::cout << "--------------------" << std::endl;

        // Stage 2: AccOrder common-neighbor greedy reordering within & across communities
        const auto t3 = std::chrono::steady_clock::now();
        const std::deque<vint> new2ori = reorder_vertices(adj, dendro);
        const auto t4 = std::chrono::steady_clock::now();
        const double stage2_sec = std::chrono::duration<double>(t4 - t3).count();
        std::cerr << "AccOrder reordering (stage 2 / total) [sec]: "
                  << std::fixed << std::setprecision(4) << stage2_sec
                  << " / " << (detect_sec + stage2_sec) << std::endl;

        std::cout << "=== ACCORDER MTX ===" << std::endl;
        write_order("acc_order.txt", new2ori);
        coo_accorder.remap_vertex(handle_vertex_remap(new2ori));
        coo_accorder.cnt_mxn(ROW_WINDOW, COL_WINDOW);
    }

    std::cout << "Log messages have been appended to " << log_name << std::endl;
    return 0;
}
