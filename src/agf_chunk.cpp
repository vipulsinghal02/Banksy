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
