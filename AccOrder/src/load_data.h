#pragma once

// Matrix Market coordinate reader based on the public-domain
// NIST Matrix Market I/O specification (https://math.nist.gov/MatrixMarket/).

#include <cstdio>
#include <cstring>
#include "common.h"

typedef char MM_typecode[4];

inline int mm_read_banner(FILE* file, MM_typecode* matcode) {
    char line[MM_MAX_LINE_LENGTH];
    char banner[MM_MAX_TOKEN_LENGTH];
    char mtx[MM_MAX_TOKEN_LENGTH];
    char crd[MM_MAX_TOKEN_LENGTH];
    char data_type[MM_MAX_TOKEN_LENGTH];
    char storage_scheme[MM_MAX_TOKEN_LENGTH];

    mm_clear_typecode(matcode);

    if (fgets(line, MM_MAX_LINE_LENGTH, file) == NULL) return MM_PREMATURE_EOF;
    if (sscanf(
            line, "%63s %63s %63s %63s %63s",
            banner, mtx, crd, data_type, storage_scheme
        ) != 5) {
        return MM_PREMATURE_EOF;
    }

    if (strcmp(banner, MatrixMarketBanner) != 0) return MM_NO_HEADER;
    if (strcmp(mtx, MM_MTX_STR) != 0) return MM_UNSUPPORTED_TYPE;
    mm_set_matrix(matcode);

    if (strcmp(crd, MM_SPARSE_STR) == 0)      mm_set_sparse(matcode);
    else if (strcmp(crd, MM_DENSE_STR) == 0)  mm_set_dense(matcode);
    else return MM_UNSUPPORTED_TYPE;

    if (strcmp(data_type, MM_REAL_STR) == 0)         mm_set_real(matcode);
    else if (strcmp(data_type, MM_COMPLEX_STR) == 0) mm_set_complex(matcode);
    else if (strcmp(data_type, MM_PATTERN_STR) == 0) mm_set_pattern(matcode);
    else if (strcmp(data_type, MM_INT_STR) == 0)     mm_set_integer(matcode);
    else return MM_UNSUPPORTED_TYPE;

    if (strcmp(storage_scheme, MM_GENERAL_STR) == 0)        mm_set_general(matcode);
    else if (strcmp(storage_scheme, MM_SYMM_STR) == 0)      mm_set_symmetric(matcode);
    else if (strcmp(storage_scheme, MM_HERM_STR) == 0)      mm_set_hermitian(matcode);
    else if (strcmp(storage_scheme, MM_SKEW_STR) == 0)      mm_set_skew(matcode);
    else return MM_UNSUPPORTED_TYPE;

    return SUCCESS;
}

inline int mm_read_mtx_crd_size(FILE* file, int* M, int* N, int* nz) {
    char line[MM_MAX_LINE_LENGTH];
    *M = *N = *nz = 0;

    do {
        if (fgets(line, MM_MAX_LINE_LENGTH, file) == NULL) return MM_PREMATURE_EOF;
    } while (line[0] == '%');

    if (sscanf(line, "%d %d %d", M, N, nz) == 3) return SUCCESS;
    int num_items_read = 0;
    do {
        num_items_read = fscanf(file, "%d %d %d", M, N, nz);
        if (num_items_read == EOF) return MM_PREMATURE_EOF;
    } while (num_items_read != 3);

    return SUCCESS;
}

// Reads nonzeros from a .mtx file into 0-based COO format; expands symmetric/hermitian matrices.
template <class dataType>
int handle_coo(FILE* file, int m, int n, int nnz, const MM_typecode matcode, COO<dataType>* coo) {
    const bool symmetric = mm_is_symmetric(matcode) || mm_is_hermitian(matcode);
    coo->rows = m;
    coo->cols = n;
    coo->row.clear();
    coo->col.clear();
    coo->data.clear();
    coo->row.reserve(symmetric ? 2 * nnz : nnz);
    coo->col.reserve(symmetric ? 2 * nnz : nnz);
    coo->data.reserve(symmetric ? 2 * nnz : nnz);

    for (int i = 0; i < nnz; ++i) {
        int row_id, col_id;
        double val = 1.0, val_im = 0.0;
        int n_read = 0;
        if (mm_is_pattern(matcode))      n_read = fscanf(file, "%d %d", &row_id, &col_id) + 1;
        else if (mm_is_complex(matcode)) n_read = fscanf(file, "%d %d %lg %lg", &row_id, &col_id, &val, &val_im) - 1;
        else                             n_read = fscanf(file, "%d %d %lg", &row_id, &col_id, &val);
        if (n_read != 3) return MM_PREMATURE_EOF;

        --row_id;
        --col_id;
        coo->row.push_back(row_id);
        coo->col.push_back(col_id);
        coo->data.push_back(static_cast<dataType>(val));
        if (symmetric && row_id != col_id) {
            coo->row.push_back(col_id);
            coo->col.push_back(row_id);
            coo->data.push_back(static_cast<dataType>(val));
        }
    }
    coo->nnz = static_cast<int>(coo->row.size());
    return SUCCESS;
}

template <class dataType>
int read_from_mtx(const char* filename, COO<dataType>* coo) {
    FILE* file = fopen(filename, "r");
    if (file == NULL) {
        perror("Error opening file");
        return MM_LOADING_FILE_ERROR;
    }

    MM_typecode matcode;
    if (mm_read_banner(file, &matcode) != SUCCESS) {
        printf("Couldn't process Matrix Market banner.\n");
        fclose(file);
        return MM_READ_BANNER_ERROR;
    }
    if (!mm_is_sparse(matcode)) {
        printf("Only coordinate (sparse) Matrix Market files are supported.\n");
        fclose(file);
        return MM_UNSUPPORTED_TYPE;
    }

    int m, n, nnz;
    if (mm_read_mtx_crd_size(file, &m, &n, &nnz) != SUCCESS) {
        fclose(file);
        return RET_ERROR;
    }
    std::cout << "rows: " << m << ", cols: " << n << ", nnz: " << nnz << std::endl;

    if (!mm_is_symmetric(matcode) && !mm_is_hermitian(matcode)) {
        printf("Input matrix is not symmetric.\n");
    }

    const int ret_code = handle_coo<dataType>(file, m, n, nnz, matcode, coo);
    fclose(file);
    return ret_code;
}
