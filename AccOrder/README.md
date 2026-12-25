# AccOrder

Graph vertex reordering for sparse Tensor Core computation in **Acc-SpMM** (*PPoPP 2025*). AccOrder first partitions the sparse graph into communities using degree-ordered greedy modularity agglomeration (inspired by Rabbit Order [1]), and then greedily orders vertices with more common neighbors next to each other—both within and across communities—to concentrate nonzeros into denser 16×8 Tensor Core blocks and reduce the total block count.

## Overview

**AccOrder** is a standalone, dependency-free C++17 re-implementation built on top of the Rabbit Order community-detection algorithm [1]. The program evaluates and reports 16×8 TC block statistics for three orderings side by side:
1. **Original**: input matrix ordering
2. **Community Order**: post-order DFS ordering over the detected community dendrogram
3. **AccOrder**: common-neighbor greedy reordering within and across communities

## Directory Structure

| Path | Description |
|---|---|
| `src/` | Main program `preprocess` |
| `examples/` | Small synthetic Matrix Market sample (`sample.mtx`) for quick verification |

Files in `src/`:

| File | Description |
|---|---|
| `preprocess.cc` | Entry point: loads a `.mtx` matrix, runs all three orderings, writes logs and `acc_order.txt` |
| `community_order.h` | Graph construction from `COO`, standalone re-implementation of degree-ordered modularity agglomeration [1], and dendrogram DFS ordering |
| `acc_order.h` | Common-neighbor greedy reordering within and across communities |
| `class.h` | `COO` sparse matrix structure: sorting, vertex remapping, and TC block counting (`cnt_mxn`) |
| `load_data.h`, `common.h` | Matrix Market (`.mtx`) coordinate reader (based on the public-domain NIST Matrix Market specification) |
| `reorder.h` | Converts a `new -> old` ordering into an `old -> new` mapping |
| `Makefile` | Build configuration |

## Requirements

- OS: Linux or macOS (POSIX; uses `<sys/stat.h>` `mkdir`)
- Compiler: `g++` (>= 7) or `clang++` (>= 5) with C++17 support (uses `__builtin_popcountll`)
- Build tool: `make`
- Hardware / external libraries: CPU-only; no external libraries (no Boost, `libnuma`, OpenMP, or CUDA required)

## Build

```sh
cd src
make                  # Uses g++ by default
make CXX=clang++      # Or specify clang++ (e.g., on macOS)
```

## Usage

Run from the `src/` directory:

```sh
cd src
./preprocess ../examples/sample.mtx
```

The program automatically creates `./log/` if it does not exist. Because the implementation is sequential and deterministic, repeated runs on the same matrix produce identical results.

Input requirements: Matrix Market `coordinate` format supporting `real`, `integer`, `pattern`, and `complex` values. `symmetric` and `hermitian` matrices are automatically expanded to include both triangles.

### Output Files

| File | Description |
|---|---|
| `log/<matrix_filename>.log` | Statistics for all three orderings; written in **append** mode so repeated runs accumulate |
| `acc_order.txt` | Vertex ordering produced by AccOrder: line `i` stores the original vertex ID mapped to new ID `i`; overwritten on each run |

### Log Format

```
===../examples/sample.mtx===

rows: 64, cols: 64, nnz: 260
=== ORIGINAL MTX ===
is sorted mtx: 1
num of tc_blocks: 30
>=16 nnz: 20 (66.67%)
--------------------
=== COMMUNITY ORDER MTX ===
is sorted mtx: 1
num of tc_blocks: 12
>=16 nnz: 9 (75.00%)
--------------------
=== ACCORDER MTX ===
is sorted mtx: 1
num of tc_blocks: 12
>=16 nnz: 9 (75.00%)
```

- `nnz`: nonzero count from the Matrix Market header (for symmetric matrices, the expanded count is larger).
- `num of tc_blocks`: every 16 rows form a row window, and every 8 non-empty columns within a window count as one block (a trailing partial group of fewer than 8 columns also counts as one block). Lower is better.
- `>=16 nnz`: number and percentage of blocks containing at least 16 nonzeros. Higher indicates denser blocks.

Window dimensions are defined by `ROW_WINDOW` and `COL_WINDOW` in `src/class.h`.

## Reference Results

16×8 `tc_blocks` (lower is better) and single-threaded end-to-end reordering runtimes (measured with `g++-16 -O3` on Apple Silicon; both timings include the shared community-detection stage):

| Dataset | Original | Community Order | AccOrder | Community Order Time | AccOrder Time (Stage 2) |
|---|---:|---:|---:|---:|---:|
| DD | 130006 | 96449 | 97271 | 0.11 s | 0.19 s (0.09 s) |
| ddi | 82496 | 48043 | 45945 | 0.03 s | 0.23 s (0.21 s) |
| OVCAR-8H | 408653 | 357007 | 341607 | 0.26 s | 0.44 s (0.20 s) |
| Yeast | 340051 | 320940 | 313441 | 0.25 s | 0.45 s (0.22 s) |
| YeastH | 662469 | 589774 | 559843 | 0.46 s | 0.77 s (0.35 s) |

## Citation

If you use AccOrder or Acc-SpMM in your research, please cite:

```bibtex
@inproceedings{zhao2025acc,
  title={Acc-SpMM: Accelerating General-purpose Sparse Matrix-Matrix Multiplication with GPU Tensor Cores},
  author={Zhao, Haisha and Li, San and Wang, Jiaheng and Zhou, Chunbao and Wang, Jue and Xin, Zhikuang and Li, Shunde and Liang, Zhiqiang and Pan, Zhijie and Liu, Fang and others},
  booktitle={Proceedings of the 30th ACM SIGPLAN Annual Symposium on Principles and Practice of Parallel Programming},
  pages={326--338},
  year={2025}
}
```

## References

1. J. Arai, H. Shiokawa, T. Yamamuro, M. Onizuka, and S. Iwamura, *"Rabbit Order: Just-in-Time Parallel Reordering for Fast Graph Analysis,"* IEEE International Parallel and Distributed Processing Symposium (IPDPS), 2016.

## License

This directory (`AccOrder/`) is **not** licensed under the repository root MIT License. It is governed by a separate **Non-Commercial Research and Evaluation License** — see [AccOrder/LICENSE](LICENSE) for full terms.

Summary of key terms:
- **Permitted**: Internal, non-commercial academic research and evaluation only.
- **Prohibited** (without prior written permission from the author): Commercial use, redistribution (source or binary), modification / derivative works, and incorporation into closed-source or proprietary software.
