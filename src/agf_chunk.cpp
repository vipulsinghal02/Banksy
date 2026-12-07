#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
using namespace Rcpp;

// Chunk builder kernel for the chunked AGF path (R/agf_chunked.R).
//
// Computes the dense g x m product P = X %*% W, where X (g x n) and W (n x m)
// are both CSC (dgCMatrix slots). Column j of P scatter-adds the sparse
// columns of X selected by column j of W, so the cost is the number of
// nonzeros touched, not g per neighbour as when X is densified first. No
// sparse intermediate is built: P is written directly.
//
// [[Rcpp::export]]
NumericMatrix agf_sparse_dense_product(IntegerVector xi, IntegerVector xp,
                                       NumericVector xx, int g,
                                       IntegerVector wi, IntegerVector wp,
                                       NumericVector wx, int nthreads = 1,
                                       bool absval = false) {
    const int m = wp.size() - 1;
    NumericMatrix P(g, m);
    const int* Xi = xi.begin();
    const int* Xp = xp.begin();
    const double* Xx = xx.begin();
    const int* Wi = wi.begin();
    const int* Wp = wp.begin();
    const double* Wx = wx.begin();
    double* Pm = P.begin();
    // Each output column is written by one thread only, and summed in the
    // same order whatever the thread count: results are bitwise identical.
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 16) num_threads(nthreads) if (nthreads > 1)
#endif
    for (int j = 0; j < m; ++j) {
        double* out = Pm + static_cast<R_xlen_t>(j) * g;
        for (int t = Wp[j]; t < Wp[j + 1]; ++t) {
            const int c = Wi[t];
            const double w = Wx[t];
            for (int s = Xp[c]; s < Xp[c + 1]; ++s) out[Xi[s]] += w * Xx[s];
        }
        if (absval) for (int r = 0; r < g; ++r) out[r] = std::fabs(out[r]);
    }
    return P;
}

// The AGF block |X C| for one chunk: C = [Cre, Cim] (n x 2m, CSC), output
// g x m with entries sqrt(re^2 + im^2). Same per-column ordering as above, so
// the result equals the R expression sqrt(re * re + im * im) exactly.
// [[Rcpp::export]]
NumericMatrix agf_sparse_dense_modulus(IntegerVector xi, IntegerVector xp,
                                       NumericVector xx, int g,
                                       IntegerVector ci, IntegerVector cp,
                                       NumericVector cx, int nthreads = 1) {
    const int m = (cp.size() - 1) / 2;
    NumericMatrix P(g, m);
    const int* Xi = xi.begin();
    const int* Xp = xp.begin();
    const double* Xx = xx.begin();
    const int* Ci = ci.begin();
    const int* Cp = cp.begin();
    const double* Cx = cx.begin();
    double* Pm = P.begin();
#ifdef _OPENMP
    #pragma omp parallel num_threads(nthreads) if (nthreads > 1)
#endif
    {
        std::vector<double> im(g);
#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 16)
#endif
        for (int j = 0; j < m; ++j) {
            double* re = Pm + static_cast<R_xlen_t>(j) * g;
            std::fill(im.begin(), im.end(), 0.0);
            for (int t = Cp[j]; t < Cp[j + 1]; ++t) {
                const int c = Ci[t];
                const double w = Cx[t];
                for (int s = Xp[c]; s < Xp[c + 1]; ++s) re[Xi[s]] += w * Xx[s];
            }
            for (int t = Cp[m + j]; t < Cp[m + j + 1]; ++t) {
                const int c = Ci[t];
                const double w = Cx[t];
                for (int s = Xp[c]; s < Xp[c + 1]; ++s) im[Xi[s]] += w * Xx[s];
            }
            for (int r = 0; r < g; ++r) re[r] = std::sqrt(re[r] * re[r] + im[r] * im[r]);
        }
    }
    return P;
}

// BLAS threads at run time, without linking to a particular BLAS: look up
// OpenBLAS's (or BLIS's / MKL's) setter in the loaded libraries. Returns the
// previous count, or -1 if no known setter is present (then nothing changes).
#if !defined(_WIN32)
#include <dlfcn.h>
#endif
// [[Rcpp::export]]
int agf_blas_threads(int n) {
#if !defined(_WIN32)
    typedef void (*setter)(int);
    typedef int (*getter)(void);
    getter get = (getter) dlsym(RTLD_DEFAULT, "openblas_get_num_threads");
    setter set = (setter) dlsym(RTLD_DEFAULT, "openblas_set_num_threads");
    if (set == NULL) {
        get = (getter) dlsym(RTLD_DEFAULT, "bli_thread_get_num_threads");
        set = (setter) dlsym(RTLD_DEFAULT, "bli_thread_set_num_threads");
    }
    if (set == NULL) {
        get = (getter) dlsym(RTLD_DEFAULT, "MKL_Get_Max_Threads");
        set = (setter) dlsym(RTLD_DEFAULT, "MKL_Set_Num_Threads");
    }
    if (set == NULL) return -1;
    int old = get ? get() : -1;
    if (n > 0) set(n);
    return old;
#else
    return -1;
#endif
}

// ---------------------------------------------------------------------------
// Sparse-block kernels (R/agf_chunked.R, .agfBlocks and friends).
//
// The BANKSY matrix for a chunk is held as two row blocks: a sparse prefix S
// (rows 0..s-1: the own expression and, when sparse enough, the neighbour
// mean) and a dense remainder H (rows s..F-1: the AGF, and the neighbour mean
// when it is dense). The covariance method accumulates G = sum R R^T over
// chunks; these kernels add each chunk's contribution in place into the LOWER
// triangle of G, so no F x F temporary is ever allocated.

#define USE_FC_LEN_T
#include <R_ext/BLAS.h>
#ifndef FCONE
#define FCONE
#endif

// Row sums, sums of squares, minima and maxima (implicit zeros included) of a
// CSC matrix with nrow rows and ncol columns.
// [[Rcpp::export]]
List agf_csc_rowstats(IntegerVector i, IntegerVector p, NumericVector x,
                      int nrow, int ncol) {
    NumericVector sum(nrow), sumsq(nrow), mn(nrow, R_PosInf), mx(nrow, R_NegInf);
    IntegerVector nnz(nrow);
    const R_xlen_t nz = x.size();
    for (R_xlen_t t = 0; t < nz; ++t) {
        const int r = i[t];
        const double v = x[t];
        sum[r] += v; sumsq[r] += v * v; nnz[r] += 1;
        if (v < mn[r]) mn[r] = v;
        if (v > mx[r]) mx[r] = v;
    }
    for (int r = 0; r < nrow; ++r) {
        if (nnz[r] < ncol) {          // the row has implicit zeros
            if (mn[r] > 0) mn[r] = 0;
            if (mx[r] < 0) mx[r] = 0;
        }
    }
    return List::create(_["sum"] = sum, _["sumsq"] = sumsq,
                        _["min"] = mn, _["max"] = mx);
}

// lower(G[0:s, 0:s]) += S S^T, S sparse (s x m, CSC). Cost: sum over columns
// of nnz(column)^2 / 2.
// [[Rcpp::export]]
void agf_gram_sparse_lower(NumericMatrix G, IntegerVector i, IntegerVector p,
                           NumericVector x) {
    const R_xlen_t F = G.nrow();
    double* g = G.begin();
    const int m = p.size() - 1;
    for (int c = 0; c < m; ++c) {
        for (int a = p[c]; a < p[c + 1]; ++a) {
            const R_xlen_t ra = i[a];
            const double va = x[a];
            for (int b = p[c]; b < p[c + 1]; ++b) {
                const R_xlen_t rb = i[b];
                if (rb > ra) continue;                    // lower: row >= col
                g[ra + rb * F] += va * x[b];
            }
        }
    }
}

// G[s + r, q] += sum_c H[r, c] * S[q, c] for the dense rows r and sparse rows
// q: the block below the sparse-sparse block, i.e. part of the lower triangle.
// Each update is a contiguous run of G's column q.
// [[Rcpp::export]]
void agf_gram_cross_lower(NumericMatrix G, IntegerVector i, IntegerVector p,
                          NumericVector x, NumericMatrix H, int s) {
    const R_xlen_t F = G.nrow();
    const R_xlen_t h = H.nrow();
    double* g = G.begin();
    const double* hm = H.begin();
    const int m = p.size() - 1;
    for (int c = 0; c < m; ++c) {
        const double* hc = hm + static_cast<R_xlen_t>(c) * h;
        for (int a = p[c]; a < p[c + 1]; ++a) {
            const double v = x[a];
            double* out = g + s + static_cast<R_xlen_t>(i[a]) * F;
            for (R_xlen_t r = 0; r < h; ++r) out[r] += v * hc[r];
        }
    }
}

// G <- G + A, in place (both F x F).
// [[Rcpp::export]]
void agf_add_inplace(NumericMatrix G, NumericMatrix A) {
    double* g = G.begin();
    const double* a = A.begin();
    const R_xlen_t n = static_cast<R_xlen_t>(G.nrow()) * G.ncol();
    for (R_xlen_t t = 0; t < n; ++t) g[t] += a[t];
}

// Copy the lower triangle of G into the upper, in place.
// [[Rcpp::export]]
void agf_symmetrize_lower(NumericMatrix G) {
    const R_xlen_t F = G.nrow();
    double* g = G.begin();
    for (R_xlen_t c = 0; c < F; ++c)
        for (R_xlen_t r = c + 1; r < F; ++r) g[c + r * F] = g[r + c * F];
}

// lower(G[s:, s:]) += alpha * H H^T with BLAS dsyrk, in place (H: (F-s) x m).
// [[Rcpp::export]]
void agf_syrk_lower(NumericMatrix G, NumericMatrix H, int s, double alpha) {
    const int F = G.nrow();
    const int h = H.nrow();
    const int m = H.ncol();
    if (h == 0 || m == 0) return;
    const double one = 1.0;
    double* g = G.begin() + s + static_cast<R_xlen_t>(s) * F;
    F77_CALL(dsyrk)("L", "N", &h, &m, &alpha, H.begin(), &h, &one, g, &F FCONE FCONE);
}

// G[, c0:(c0+k)] += B (F x k), in place: used to add a worker's covariance
// matrix, read from disk a block of columns at a time.
// [[Rcpp::export]]
void agf_add_cols_inplace(NumericMatrix G, NumericVector B, int c0) {
    const R_xlen_t F = G.nrow();
    double* g = G.begin() + static_cast<R_xlen_t>(c0) * F;
    const R_xlen_t n = B.size();
    const double* b = B.begin();
    for (R_xlen_t t = 0; t < n; ++t) g[t] += b[t];
}

// ---------------------------------------------------------------------------
// Whole-chunk builder (dense blocks, in-memory X): the raw BANKSY columns
// rbind(own, |X W0|, |X C|) for the cells J, straight from the CSC slots of
// X, W0, Cre and Cim, with no R-level subsetting. OpenMP over the chunk's
// cells; each output column is written by one thread, in the same order as
// agf_sparse_dense_product / agf_sparse_dense_modulus, so the result equals
// the R path bitwise. J is 0-based. F = 2g (no AGF) or 3g.
// [[Rcpp::export]]
NumericMatrix agf_build_dense(IntegerVector xi, IntegerVector xp,
                              NumericVector xx, int g, IntegerVector J,
                              IntegerVector w0i, IntegerVector w0p,
                              NumericVector w0x,
                              IntegerVector cri, IntegerVector crp,
                              NumericVector crx,
                              IntegerVector cii, IntegerVector cip,
                              NumericVector cix,
                              bool agf, int nthreads = 1) {
    const int nj = J.size();
    const R_xlen_t F = static_cast<R_xlen_t>(agf ? 3 : 2) * g;
    NumericMatrix out(F, nj);
    const int* Xi = xi.begin(); const int* Xp = xp.begin(); const double* Xx = xx.begin();
    const int* Jp = J.begin();
    const int* W0i = w0i.begin(); const int* W0p = w0p.begin(); const double* W0x = w0x.begin();
    const int* Cri = agf ? cri.begin() : NULL; const int* Crp = agf ? crp.begin() : NULL;
    const double* Crx = agf ? crx.begin() : NULL;
    const int* Cii = agf ? cii.begin() : NULL; const int* Cip = agf ? cip.begin() : NULL;
    const double* Cix = agf ? cix.begin() : NULL;
    double* O = out.begin();
#ifdef _OPENMP
    #pragma omp parallel num_threads(nthreads) if (nthreads > 1)
#endif
    {
        std::vector<double> im(agf ? g : 0);
#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 16)
#endif
        for (int j = 0; j < nj; ++j) {
            const int c = Jp[j];
            double* own = O + static_cast<R_xlen_t>(j) * F;
            double* h0 = own + g;
            for (int s = Xp[c]; s < Xp[c + 1]; ++s) own[Xi[s]] = Xx[s];
            for (int t = W0p[c]; t < W0p[c + 1]; ++t) {
                const int k = W0i[t]; const double w = W0x[t];
                for (int s = Xp[k]; s < Xp[k + 1]; ++s) h0[Xi[s]] += w * Xx[s];
            }
            for (int r = 0; r < g; ++r) h0[r] = std::fabs(h0[r]);
            if (agf) {
                double* re = h0 + g;
                std::fill(im.begin(), im.end(), 0.0);
                for (int t = Crp[c]; t < Crp[c + 1]; ++t) {
                    const int k = Cri[t]; const double w = Crx[t];
                    for (int s = Xp[k]; s < Xp[k + 1]; ++s) re[Xi[s]] += w * Xx[s];
                }
                for (int t = Cip[c]; t < Cip[c + 1]; ++t) {
                    const int k = Cii[t]; const double w = Cix[t];
                    for (int s = Xp[k]; s < Xp[k + 1]; ++s) im[Xi[s]] += w * Xx[s];
                }
                for (int r = 0; r < g; ++r) re[r] = std::sqrt(re[r] * re[r] + im[r] * im[r]);
            }
        }
    }
    return out;
}

// Row statistics of the columns cols (0-based) of a dense matrix H: mean,
// sum of squared deviations (two passes, as .agfStatsChunk), min and max.
// OpenMP over blocks of rows; each block walks the columns contiguously.
// [[Rcpp::export]]
List agf_dense_rowstats(NumericMatrix H, IntegerVector cols, int nthreads = 1) {
    const R_xlen_t F = H.nrow();
    const int m = cols.size();
    NumericVector mean(F), m2(F), mn(F, R_PosInf), mx(F, R_NegInf);
    const double* h = H.begin();
    const int* cp = cols.begin();
    double* Mu = mean.begin(); double* M2 = m2.begin();
    double* Mn = mn.begin(); double* Mx = mx.begin();
    const R_xlen_t B = 512;
    const R_xlen_t nb = (F + B - 1) / B;
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 1) num_threads(nthreads) if (nthreads > 1)
#endif
    for (R_xlen_t b = 0; b < nb; ++b) {
        const R_xlen_t r0 = b * B, r1 = std::min(F, r0 + B);
        for (int k = 0; k < m; ++k) {
            const double* col = h + static_cast<R_xlen_t>(cp[k]) * F;
            for (R_xlen_t r = r0; r < r1; ++r) {
                const double v = col[r];
                Mu[r] += v;
                if (v < Mn[r]) Mn[r] = v;
                if (v > Mx[r]) Mx[r] = v;
            }
        }
        for (R_xlen_t r = r0; r < r1; ++r) Mu[r] /= m;
        for (int k = 0; k < m; ++k) {
            const double* col = h + static_cast<R_xlen_t>(cp[k]) * F;
            for (R_xlen_t r = r0; r < r1; ++r) { const double e = col[r] - Mu[r]; M2[r] += e * e; }
        }
    }
    return List::create(_["n"] = static_cast<double>(m), _["mean"] = mean,
                        _["m2"] = m2, _["min"] = mn, _["max"] = mx);
}

// d[, grp[j]] * H[, j] for every column j, as a new matrix (H is not
// changed; d: F x n_groups; grp 0-based). OpenMP over columns.
// [[Rcpp::export]]
NumericMatrix agf_scale_cols_by_group(NumericMatrix H, NumericMatrix d,
                                      IntegerVector grp, int nthreads = 1) {
    const R_xlen_t F = H.nrow();
    const int m = H.ncol();
    NumericMatrix out(F, m);
    const double* h = H.begin();
    double* o = out.begin();
    const double* dd = d.begin();
    const int* gp = grp.begin();
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(nthreads) if (nthreads > 1)
#endif
    for (int j = 0; j < m; ++j) {
        const double* col = h + static_cast<R_xlen_t>(j) * F;
        double* oc = o + static_cast<R_xlen_t>(j) * F;
        const double* dg = dd + static_cast<R_xlen_t>(gp[j]) * F;
        for (R_xlen_t r = 0; r < F; ++r) oc[r] = dg[r] * col[r];
    }
    return out;
}
