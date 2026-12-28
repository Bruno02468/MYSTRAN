// SPDX-License-Identifier: MIT
#include "amgcl_bridge.h"

#ifdef MYSTRAN_HAVE_AMGCL
#include <amgcl/amg.hpp>
#include <amgcl/backend/builtin.hpp>
#include <amgcl/coarsening/smoothed_aggregation.hpp>
#include <amgcl/relaxation/gauss_seidel.hpp>
#include <amgcl/relaxation/spai0.hpp>
#include <omp.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <memory>
#include <new>
#include <vector>

namespace {
using clock_type = std::chrono::steady_clock;
using backend = amgcl::backend::builtin<double, int32_t, mys_amg_index>;
using matrix = backend::matrix;
using vector = backend::vector;
using sgs_amg = amgcl::amg<backend, amgcl::coarsening::smoothed_aggregation,
                           amgcl::relaxation::gauss_seidel>;
using spai_amg = amgcl::amg<backend, amgcl::coarsening::smoothed_aggregation,
                            amgcl::relaxation::spai0>;

struct thread_scope {
    int old = omp_get_max_threads();
    int dynamic = omp_get_dynamic();
    explicit thread_scope(int threads) {
        omp_set_dynamic(0);
        omp_set_num_threads(threads);
    }
    ~thread_scope() {
        omp_set_num_threads(old);
        omp_set_dynamic(dynamic);
    }
};

struct context {
    int32_t n, maxiter, threads;
    double tol;
    std::vector<double> scale;
    std::shared_ptr<matrix> a;
    std::unique_ptr<sgs_amg> sgs;
    std::unique_ptr<spai_amg> spai;
    mys_amg_info info{};
    void apply(const vector &r, vector &z) const {
        if (sgs) sgs->apply(r, z);
        else spai->apply(r, z);
    }
};

double elapsed(clock_type::time_point t) {
    return std::chrono::duration<double>(clock_type::now() - t).count();
}

double dot(int32_t n, const vector &a, const vector &b) {
    double d = 0;
#pragma omp parallel for reduction(+:d) if(n > 4096)
    for (int32_t i = 0; i < n; ++i) d += a[i] * b[i];
    return d;
}

void multiply(const matrix &a, const vector &x, vector &y) {
    const int32_t n = static_cast<int32_t>(a.nrows);
#pragma omp parallel for if(n > 4096)
    for (int32_t i = 0; i < n; ++i) {
        double s = 0;
        for (auto k = a.ptr[i]; k < a.ptr[i+1]; ++k) s += a.val[k] * x[a.col[k]];
        y[i] = s;
    }
}

// Verify sorted full storage and diagonals, then pair off the two copies of
// each entry in O(nnz+n) with one advancing cursor per row. Require symmetry
// to roundoff, not merely similar sparsity. Average roundoff-sized differences
// to give PCG an exactly symmetric scaled matrix.
bool make_matrix(context &c, mys_amg_index nnz, const mys_amg_index *ap,
                 const int32_t *ai, const double *ax) {
    const auto n = c.n;
    if (!ap || !ai || !ax || nnz < n ||
        nnz == std::numeric_limits<mys_amg_index>::max() ||
        ap[0] != 1 || ap[n] != nnz + 1) return false;
    c.scale.resize(n);
    auto a = std::make_shared<matrix>();
    a->set_size(n, n);
    std::vector<mys_amg_index> next(n);
    for (int32_t i = 0; i < n; ++i) {
        if (ap[i] < 1 || ap[i+1] <= ap[i] || ap[i+1] > nnz+1) return false;
        int32_t last = 0;
        double diag = 0;
        for (auto k = ap[i]-1; k < ap[i+1]-1; ++k) {
            if (ai[k] <= last || ai[k] > n || !std::isfinite(ax[k])) return false;
            last = ai[k];
            if (last == i+1) diag = ax[k];
        }
        if (!(diag > 0)) return false;
        c.scale[i] = 1.0 / std::sqrt(diag);
        a->ptr[i] = next[i] = ap[i]-1;
    }
    a->ptr[n] = nnz;
    a->set_nonzeros(static_cast<size_t>(nnz));
    for (int32_t i = 0; i < n; ++i) {
        for (auto k = a->ptr[i]; k < a->ptr[i+1]; ++k) {
            const int32_t j = ai[k]-1;
            a->col[k] = j;
            if (j < i) continue;
            if (next[i] != k) return false;
            ++next[i];
            if (j == i) { a->val[k] = 1; continue; }
            auto l = next[j]++;
            if (l >= a->ptr[j+1] || ai[l] != i+1) return false;
            const double u = ax[k], v = ax[l];
            if (std::abs(u-v) > 64 * std::numeric_limits<double>::epsilon() *
                                std::max(std::abs(u), std::abs(v))) return false;
            const long double scaled = (0.5L*u + 0.5L*v) *
                                       c.scale[i] * c.scale[j];
            const double value = static_cast<double>(scaled);
            if (!std::isfinite(value)) return false;
            a->val[k] = a->val[l] = value;
        }
        if (next[i] != a->ptr[i+1]) return false;
    }
    c.a = std::move(a);
    return true;
}

// For S K S, rigid displacements transform as S^-1 B. Normalise and
// remove globally dependent modes before passing row-major data to AMGCL.
void prepare_basis(const context &c, int nmodes, const double *basis,
                   amgcl::coarsening::nullspace_params &ns) {
    if (!nmodes) return;
    // Work in the final row-major layout, then compact dependent columns
    // in-place, avoiding a second n-by-6 temporary.
    auto &q = ns.B;
    q.resize(static_cast<size_t>(c.n)*nmodes);
    int used = 0;
    for (int m = 0; m < nmodes; ++m) {
        long double largest = 0;
        for (int32_t i = 0; i < c.n; ++i) {
            long double t = static_cast<long double>(basis[static_cast<size_t>(i)*nmodes+m]) / c.scale[i];
            if (!std::isfinite(t)) {
                std::vector<double>().swap(q);
                return;  // use algebraic candidates instead
            }
            largest = std::max(largest, std::abs(t));
        }
        if (largest == 0) continue;
        double initial = 0;
        for (int32_t i = 0; i < c.n; ++i) {
            const auto k = static_cast<size_t>(i)*nmodes;
            double &v = q[k+used];
            v = static_cast<double>((static_cast<long double>(basis[k+m]) / c.scale[i]) / largest);
            initial += v*v;
        }
        for (int pass = 0; pass < 2; ++pass)
            for (int j = 0; j < used; ++j) {
                double d = 0;
                for (int32_t i = 0; i < c.n; ++i) {
                    const auto k = static_cast<size_t>(i)*nmodes;
                    d += q[k+used]*q[k+j];
                }
                for (int32_t i = 0; i < c.n; ++i) {
                    const auto k = static_cast<size_t>(i)*nmodes;
                    q[k+used] -= d*q[k+j];
                }
            }
        double norm = 0;
        for (int32_t i = 0; i < c.n; ++i) {
            const double v = q[static_cast<size_t>(i)*nmodes+used];
            norm += v*v;
        }
        if (norm <= initial*1e-24) continue;
        norm = std::sqrt(norm);
        for (int32_t i = 0; i < c.n; ++i) q[static_cast<size_t>(i)*nmodes+used] /= norm;
        ++used;
    }
    ns.cols = used;
    if (used != nmodes) {
        for (int32_t i = 0; i < c.n; ++i)
            for (int j = 0; j < used; ++j)
                q[static_cast<size_t>(i)*used+j] = q[static_cast<size_t>(i)*nmodes+j];
        q.resize(static_cast<size_t>(c.n)*used);
    }
}

template<class AMG>
std::unique_ptr<AMG> make_amg(context &c, int nmodes, const double *basis) {
    typename AMG::params p;
    p.allow_rebuild = false;
    p.npre = p.npost = p.ncycle = p.pre_cycles = 1;
    // Small coarse solve, so setup does not turn into another large direct solve.
    p.coarse_enough = 256;
    p.max_levels = 12;
    prepare_basis(c, nmodes, basis, p.coarsening.nullspace);
    c.info.modes = p.coarsening.nullspace.cols;
    if (c.info.modes) p.coarsening.aggr.eps_strong = 0;
    auto result = std::unique_ptr<AMG>(new AMG(c.a, p));
    // AMGCL 1.5.1 retains the input parameters even when rebuild is disabled.
    // Release the stored fine-grid candidates; they are not needed by apply().
    std::vector<double>().swap(result->prm.coarsening.nullspace.B);
    return result;
}

// Independent original-coordinate backward-error tests. Long double
// accumulation helps for mixed translational/rotational stiffness scales.
bool verify(const context &c, const mys_amg_index *ap, const int32_t *ai,
            const double *ax, const double *rhs, const vector &x,
            double rhs_scale, vector &candidate, mys_amg_info &info) {
    long double norm_x = 0, norm_b = 0, norm_a = 0, norm_r = 0, comp = 0;
    for (int32_t i = 0; i < c.n; ++i) {
        candidate[i] = static_cast<double>(static_cast<long double>(x[i])*rhs_scale*c.scale[i]);
        if (!std::isfinite(candidate[i])) return false;
        norm_x = std::max(norm_x, std::abs(static_cast<long double>(candidate[i])));
        norm_b = std::max(norm_b, std::abs(static_cast<long double>(rhs[i])));
    }
    int invalid = 0;
#pragma omp parallel for reduction(max:norm_a,norm_r,comp) reduction(|:invalid) if(c.n > 4096)
    for (int32_t i = 0; i < c.n; ++i) {
        long double sum = 0, row = 0, denom = std::abs(static_cast<long double>(rhs[i]));
        for (auto k = ap[i]-1; k < ap[i+1]-1; ++k) {
            long double a = ax[k], v = a*candidate[ai[k]-1];
            sum += v;
            row += std::abs(a);
            denom += std::abs(v);
        }
        long double r = std::abs(static_cast<long double>(rhs[i])-sum);
        if (!std::isfinite(r) || !std::isfinite(denom) || !std::isfinite(row)) invalid = 1;
        norm_a = std::max(norm_a, row);
        norm_r = std::max(norm_r, r);
        if (denom > 0) comp = std::max(comp, r/denom);
        else if (r != 0) invalid = 1;
    }
    long double denom = norm_a*norm_x + norm_b;
    if (invalid || !std::isfinite(denom)) return false;
    info.backward_error = denom > 0 ? static_cast<double>(norm_r/denom) : 0;
    info.componentwise_error = static_cast<double>(comp);
    return info.backward_error <= 1e-10 && info.componentwise_error <= 1e-8;
}
} // namespace

extern "C" int32_t mys_amg_setup(int32_t n, mys_amg_index nnz,
    const mys_amg_index *ap, const int32_t *ai, const double *ax,
    int32_t nmodes, const double *basis, int32_t threads, double tol,
    int32_t maxiter, int32_t smoother, void **handle, mys_amg_info *info) {
    if (!handle || !info) return MYS_AMG_INVALID;
    *handle = nullptr;
    *info = {};
    if (n <= 0 || nmodes < 0 || nmodes > 6 || (nmodes && !basis) ||
        threads < 0 || !(tol > 0 && tol < 1) || maxiter <= 0 ||
        (smoother != MYS_AMG_SGS && smoother != MYS_AMG_SPAI0))
        return MYS_AMG_INVALID;
    const auto start = clock_type::now();
    try {
        std::unique_ptr<context> c(new context);
        c->n = n;
        c->threads = std::min(threads ? threads : omp_get_max_threads(), omp_get_thread_limit());
        c->tol = tol;
        c->maxiter = maxiter;
        c->info.smoother = smoother;
        c->info.threads = c->threads;
        thread_scope omp(c->threads);
        if (!make_matrix(*c, nnz, ap, ai, ax)) return MYS_AMG_INVALID;
        try {
            if (smoother == MYS_AMG_SGS) c->sgs = make_amg<sgs_amg>(*c, nmodes, basis);
            else c->spai = make_amg<spai_amg>(*c, nmodes, basis);
        } catch (const std::bad_alloc &) {
            throw;
        } catch (...) {
            if (!nmodes) throw;
            if (smoother == MYS_AMG_SGS) c->sgs = make_amg<sgs_amg>(*c, 0, nullptr);
            else c->spai = make_amg<spai_amg>(*c, 0, nullptr);
        }
        c->info.hierarchy_bytes = static_cast<int64_t>(
            (c->sgs ? c->sgs->bytes() : c->spai->bytes()) + c->scale.size()*sizeof(double));
        c->info.setup_seconds = elapsed(start);
        *info = c->info;
        *handle = c.release();
        return MYS_AMG_OK;
    } catch (const std::bad_alloc &) { return MYS_AMG_MEMORY; }
      catch (...) { return MYS_AMG_SETUP_FAILED; }
}

extern "C" int32_t mys_amg_solve(void *handle, const mys_amg_index *ap,
    const int32_t *ai, const double *ax, double *rhs, mys_amg_info *info) {
    if (!handle || !ap || !ai || !ax || !rhs || !info) return MYS_AMG_INVALID;
    auto &c = *static_cast<context*>(handle);
    *info = c.info;
    info->scaled_residual = info->backward_error = info->componentwise_error =
        std::numeric_limits<double>::infinity();
    const auto start = clock_type::now();
    auto finish = [&](int32_t code) { info->solve_seconds = elapsed(start); return code; };
    try {
        thread_scope omp(c.threads);
        const auto n = c.n;
        vector x(n), r(n), z(n), p(n), w(n);
        double rhs_scale = 0;
        for (int32_t i = 0; i < n; ++i) {
            if (!std::isfinite(rhs[i])) return finish(MYS_AMG_INVALID);
            r[i] = rhs[i]*c.scale[i];
            if (!std::isfinite(r[i])) return finish(MYS_AMG_INVALID);
            rhs_scale = std::max(rhs_scale, std::abs(r[i]));
        }
        if (rhs_scale == 0) {
            // Do not accept underflow of a nonzero original load.
            for (int32_t i = 0; i < n; ++i)
                if (rhs[i] != 0) return finish(MYS_AMG_INVALID);
            info->scaled_residual = info->backward_error = info->componentwise_error = 0;
            return finish(MYS_AMG_OK);
        }
        for (int32_t i = 0; i < n; ++i) {
            r[i] /= rhs_scale; x[i] = 0;
        }
        const double bnorm = std::sqrt(dot(n,r,r));
        double rho_old = 0;
        bool restart = true;
        for (int32_t step = 0; step < c.maxiter; ++step) {
            info->iterations = step+1;
            c.apply(r,z);
            const double rho = dot(n,r,z);
            if (!(rho > 0) || !std::isfinite(rho)) return finish(MYS_AMG_BAD_PRECONDITIONED_PRODUCT);
            const double beta = restart ? 0 : rho/rho_old;
            if (!std::isfinite(beta)) return finish(MYS_AMG_BREAKDOWN);
#pragma omp parallel for if(n > 4096)
            for (int32_t i = 0; i < n; ++i) p[i] = restart ? z[i] : z[i]+beta*p[i];
            multiply(*c.a,p,w);
            const double curvature = dot(n,p,w);
            if (!std::isfinite(curvature)) return finish(MYS_AMG_BREAKDOWN);
            if (!(curvature > 0)) return finish(MYS_AMG_NONPOSITIVE_CURVATURE);
            const double alpha = rho/curvature;
            if (!std::isfinite(alpha)) return finish(MYS_AMG_BREAKDOWN);
#pragma omp parallel for if(n > 4096)
            for (int32_t i = 0; i < n; ++i) { x[i] += alpha*p[i]; r[i] -= alpha*w[i]; }
            double rel = std::sqrt(dot(n,r,r))/bnorm;
            if (!std::isfinite(rel)) return finish(MYS_AMG_BREAKDOWN);
            info->scaled_residual = rel;
            restart = false;
            // Check actual residual before accepting. Restart if recurrence
            // drifted; use the same scratch z for independently checked x.
            if (rel <= c.tol || step+1 == c.maxiter) {
                multiply(*c.a,x,w);
#pragma omp parallel for if(n > 4096)
                for (int32_t i = 0; i < n; ++i) r[i] = (rhs[i]*c.scale[i])/rhs_scale-w[i];
                rel = std::sqrt(dot(n,r,r))/bnorm;
                info->scaled_residual = rel;
                if (!std::isfinite(rel)) return finish(MYS_AMG_BREAKDOWN);
                if (rel <= c.tol) {
                    if (verify(c,ap,ai,ax,rhs,x,rhs_scale,z,*info)) {
                        for (int32_t i = 0; i < n; ++i) rhs[i] = z[i];
                        return finish(MYS_AMG_OK);
                    }
                    // Componentwise verification may be stricter than AMGTOL.
                    // Continue with refreshed residual unless no progress is possible.
                    if (rel == 0) return finish(MYS_AMG_BAD_RESIDUAL);
                }
                restart = true;
            }
            rho_old = rho;
        }
        return finish(info->scaled_residual <= c.tol ? MYS_AMG_BAD_RESIDUAL : MYS_AMG_NO_CONVERGENCE);
    } catch (const std::bad_alloc &) { return finish(MYS_AMG_MEMORY); }
      catch (...) { return finish(MYS_AMG_BREAKDOWN); }
}

extern "C" void mys_amg_free(void **handle) {
    if (handle) { delete static_cast<context*>(*handle); *handle = nullptr; }
}
#else
extern "C" int32_t mys_amg_setup(int32_t, mys_amg_index, const mys_amg_index*,
    const int32_t*, const double*, int32_t, const double*, int32_t, double,
    int32_t, int32_t, void **handle, mys_amg_info *info) {
    if (handle) *handle = nullptr;
    if (info) *info = {};
    return MYS_AMG_UNAVAILABLE;
}
extern "C" int32_t mys_amg_solve(void*, const mys_amg_index*, const int32_t*,
    const double*, double*, mys_amg_info *info) {
    if (info) *info = {};
    return MYS_AMG_UNAVAILABLE;
}
extern "C" void mys_amg_free(void **handle) { if (handle) *handle = nullptr; }
#endif
