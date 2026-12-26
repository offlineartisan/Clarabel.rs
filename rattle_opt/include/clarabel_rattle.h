#ifndef CLARABEL_RATTLE_H
#define CLARABEL_RATTLE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Verified scalar CSC transpose axpby (y = a * A^T * x + b * y), binary64.
 *
 * Preconditions (required by Rattle `#![total]` contract):
 *   - colptr_ptr != NULL, colptr_len == n + 1
 *   - rowval_ptr != NULL, rowval_len == nnz
 *   - nzval_ptr  != NULL, nzval_len  == nnz
 *   - x_ptr      != NULL, x_len      == m
 *   - y_ptr      != NULL, y_len      == n (non-aliasing with x_ptr and nzval_ptr)
 *   - For all 0 <= j < n: colptr[j] <= colptr[j + 1] <= nnz
 *   - For all 0 <= k < nnz: rowval[k] < m
 */
void clarabel_rattle_csc_axpby_t_f64_base(
    size_t m,
    size_t n,
    size_t nnz,
    const uint32_t *colptr_ptr,
    size_t colptr_len,
    const uint32_t *rowval_ptr,
    size_t rowval_len,
    const double *nzval_ptr,
    size_t nzval_len,
    const double *x_ptr,
    size_t x_len,
    double *y_ptr,
    size_t y_len,
    double a,
    double b
);

/*
 * Verified 4-way striped AVX2/FMA CSC transpose axpby (y = a * A^T * x + b * y), binary64.
 *
 * Preconditions: identical to clarabel_rattle_csc_axpby_t_f64_base.
 */
void clarabel_rattle_csc_axpby_t_f64_opt(
    size_t m,
    size_t n,
    size_t nnz,
    const uint32_t *colptr_ptr,
    size_t colptr_len,
    const uint32_t *rowval_ptr,
    size_t rowval_len,
    const double *nzval_ptr,
    size_t nzval_len,
    const double *x_ptr,
    size_t x_len,
    double *y_ptr,
    size_t y_len,
    double a,
    double b
);

#ifdef __cplusplus
}
#endif

#endif /* CLARABEL_RATTLE_H */
