#include <Rcpp.h>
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
                                       NumericVector wx) {
    const int m = wp.size() - 1;
    NumericMatrix P(g, m);
    const int* Xi = xi.begin();
    const int* Xp = xp.begin();
    const double* Xx = xx.begin();
    for (int j = 0; j < m; ++j) {
        double* out = P.begin() + static_cast<R_xlen_t>(j) * g;
        for (int t = wp[j]; t < wp[j + 1]; ++t) {
            const int c = wi[t];
            const double w = wx[t];
            for (int s = Xp[c]; s < Xp[c + 1]; ++s) out[Xi[s]] += w * Xx[s];
        }
    }
    return P;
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
