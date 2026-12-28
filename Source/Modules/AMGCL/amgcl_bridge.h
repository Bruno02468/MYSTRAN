// SPDX-License-Identifier: MIT
#ifndef MYSTRAN_AMGCL_BRIDGE_H
#define MYSTRAN_AMGCL_BRIDGE_H

#include <stdint.h>

#ifdef MYSTRAN_ILP64
typedef int64_t mys_amg_index;
#else
typedef int32_t mys_amg_index;
#endif

#ifdef __cplusplus
extern "C" {
#endif

enum mys_amg_status {
    MYS_AMG_OK = 0,
    MYS_AMG_UNAVAILABLE = 1,
    MYS_AMG_INVALID = 2,
    MYS_AMG_SETUP_FAILED = 3,
    MYS_AMG_MEMORY = 4,
    MYS_AMG_BREAKDOWN = 5,
    MYS_AMG_NO_CONVERGENCE = 6,
    MYS_AMG_BAD_RESIDUAL = 7,
    MYS_AMG_BAD_PRECONDITIONED_PRODUCT = 8,
    MYS_AMG_NONPOSITIVE_CURVATURE = 9
};

enum mys_amg_smoother { MYS_AMG_SGS = 0, MYS_AMG_SPAI0 = 1 };

typedef struct {
    int32_t iterations, modes, smoother, threads;
    int64_t hierarchy_bytes;
    double setup_seconds, solve_seconds, scaled_residual, backward_error, componentwise_error;
} mys_amg_info;

// Full, sorted, one-based symmetric CSR. B is n rows of nmodes contiguous
// entries, in original displacement coordinates (may be null if nmodes=0).
// Matrix and basis are borrowed only during setup; setup owns the hierarchy.
// A successful setup must be paired with free. On failure *handle is null.
int32_t mys_amg_setup(int32_t n, mys_amg_index nnz,
    const mys_amg_index *ap, const int32_t *ai, const double *ax,
    int32_t nmodes, const double *basis, int32_t threads, double tol,
    int32_t maxiter, int32_t smoother, void **handle, mys_amg_info *info);

// Matrix must be identical to setup input. The RHS is overwritten ONLY
// after convergence and independent verification against the original matrix.
int32_t mys_amg_solve(void *handle, const mys_amg_index *ap,
    const int32_t *ai, const double *ax, double *rhs, mys_amg_info *info);
void mys_amg_free(void **handle);

#ifdef __cplusplus
}
#endif
#endif
