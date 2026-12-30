# Acc-SpMM


- This repository is the official implementation of Acc-SpMM: Accelerating General-purpose Sparse Matrix-Matrix Multiplication with GPU Tensor Cores, PPoPP2025.
    - [arXiv](https://arxiv.org/pdf/2501.09251)
    - [ACM Digital Library](https://dl.acm.org/doi/10.1145/3710848.3710888)


## Requirements

- Supported GPU: 
    - A800 
    - H100
    - RTX4090
- CUDA >= 11.8

## Usage

1. Clone the repository

    ```
    git clone https://github.com/Hyaloid/AccSpMM.git
    cd AccSpMM
    ```

2. Run the code

    ```
    mkdir build && cd build
    cmake .. && make
    cd ..
    ./mma $file_path $feature_dim   # you can use the matrix in folder dataset/test
    ```

## Graph Reordering (AccOrder)

The [AccOrder/](AccOrder/) subdirectory provides a standalone, dependency-free C++17 CPU implementation of the graph vertex reordering algorithm used in Acc-SpMM to concentrate nonzeros into denser 16×8 Tensor Core blocks.

### Requirements

- `g++` (>= 7) or `clang++` (>= 5) with C++17 support
- `make`
- CPU-only (no CUDA, Boost, OpenMP, or other external libraries required)

### Build and Run

```sh
cd AccOrder/src
make                  # Uses g++ by default; on macOS you can use: make CXX=clang++
./preprocess ../examples/sample.mtx
```

Replace `../examples/sample.mtx` with any Matrix Market (`.mtx`) coordinate file. Running `./preprocess` generates:

- `AccOrder/src/acc_order.txt`: the reordered vertex mapping (line `i` stores the original vertex ID mapped to new ID `i`)
- `AccOrder/src/log/<matrix_filename>.log`: 16×8 TC block statistics comparing **Original**, **Community Order**, and **AccOrder**

For full documentation, log format details, and benchmark results, see [AccOrder/README.md](AccOrder/README.md).

## License

Unless otherwise noted, this repository is licensed under the MIT License (see [LICENSE](LICENSE)).

> **Note:** The [AccOrder/](AccOrder/) subdirectory is governed by its own separate **Non-Commercial Research and Evaluation License** (no commercial use, no redistribution, no modification, and no closed-source incorporation). See [AccOrder/LICENSE](AccOrder/LICENSE) for details.

## Citation

To cite this project, you can use the following BibTex citation.

```
@inproceedings{zhao2025acc,
  title={Acc-SpMM: Accelerating General-purpose Sparse Matrix-Matrix Multiplication with GPU Tensor Cores},
  author={Zhao, Haisha and Li, San and Wang, Jiaheng and Zhou, Chunbao and Wang, Jue and Xin, Zhikuang and Li, Shunde and Liang, Zhiqiang and Pan, Zhijie and Liu, Fang and others},
  booktitle={Proceedings of the 30th ACM SIGPLAN Annual Symposium on Principles and Practice of Parallel Programming},
  pages={326--338},
  year={2025}
}
```