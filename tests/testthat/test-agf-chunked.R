# Test funcs. in agf_chunked.R

library(SummarizedExperiment)
library(SingleCellExperiment)
library(SpatialExperiment)

set.seed(2024)
spe <- simulateDataset(n_cells = 1500, n_genes = 60, n_rings = 6)

npcs <- 10L
lambda <- 0.3
k_geom <- c(15L, 30L)
pca_name <- sprintf("PCA_M1_lam%s", lambda)

# Sine of the largest principal angle between the leading-k embeddings: 0
# means the same subspace. Compare subspaces, since PC signs are arbitrary.
sin_theta <- function(e1, e2, k) {
    q1 <- qr.Q(qr(e1[, seq_len(k), drop = FALSE]))
    q2 <- qr.Q(qr(e2[, seq_len(k), drop = FALSE]))
    sqrt(max(0, 1 - min(svd(crossprod(q1, q2))$d)^2))
}

dense_pca <- function(se, ...) {
    ref <- computeBanksy(se, assay_name = "counts", compute_agf = TRUE,
                         k_geom = k_geom, verbose = FALSE)
    reducedDim(suppressMessages(runBanksyPCA(
        ref, use_agf = TRUE, lambda = lambda, npcs = npcs, lazy = FALSE,
        seed = 1000, ...)), pca_name)
}

agf_pca <- function(se, ...) {
    reducedDim(suppressMessages(runBanksyPCA(
        se, assay_name = "counts", use_agf = TRUE, lambda = lambda,
        npcs = npcs, k_geom = k_geom, lazy = TRUE, verbose = FALSE, ...)),
        pca_name)
}

# Two copies of spe far apart in space, the second with doubled counts so
# per-group scaling matters. Built directly: cbind() on SpatialExperiment
# does not dispatch from the package test environment.
two_samples <- function() {
    xy <- spatialCoords(spe)
    xy_b <- xy
    xy_b[, 1] <- xy_b[, 1] + 100
    cnt <- counts(spe)
    cnt_b <- cnt * 2
    colnames(cnt_b) <- paste0(colnames(cnt), "_b")
    rownames(xy_b) <- colnames(cnt_b)
    SpatialExperiment(
        assays = list(counts = cbind(cnt, cnt_b)),
        spatialCoords = rbind(xy, xy_b),
        colData = S4Vectors::DataFrame(
            sample = rep(c("a", "b"), each = ncol(spe))))
}
both <- two_samples()

test_that("chunks rebuild the BANKSY matrix exactly", {
    ref <- computeBanksy(spe, assay_name = "counts", compute_agf = TRUE,
                         k_geom = k_geom, verbose = FALSE)
    z_ref <- unname(as.matrix(getBanksyMatrix(
        ref, M = 1, lambda = lambda, scale = TRUE, verbose = FALSE)))

    locs <- spatialCoords(spe)
    knn <- lapply(k_geom, function(k) computeNeighbors(locs, k_geom = k))
    ctrl <- .agfControl(list(chunk_size = 137L), npcs, NULL)
    prep <- .agfPrepare(counts(spe), knn[[1]], knn[[2]], locs, NULL,
                        scale = TRUE, split_scale = FALSE, ctrl = ctrl,
                        npcs = npcs, seed = NULL, verbose = FALSE)
    expect_gt(length(prep$chunks), 1L)
    expect_equal(.agfFullMatrix(prep, lambda), z_ref, tolerance = 1e-10)
})

test_that("sparse (C++) and dense chunk builders agree", {
    # counts(spe) is a base matrix (dense path); a dgCMatrix takes the C++
    # scatter-add kernel. Zero out most entries so sparsity matters.
    x <- counts(spe)
    x[x < 12] <- 0
    xs <- as(x, "dgCMatrix")
    locs <- spatialCoords(spe)
    knn <- lapply(k_geom, function(k) computeNeighbors(locs, k_geom = k))
    mats <- .agfWeightMats(knn[[1]], knn[[2]], ncol(x))
    J <- c(5L, 1L, 300L, 1200L, 77L)
    expect_equal(.agfChunkRaw(xs, mats, J), .agfChunkRaw(x, mats, J),
                 tolerance = 1e-12)
})

test_that("gram matches the dense path", {
    e_dense <- dense_pca(spe)
    e_gram <- agf_pca(spe, agf_control = list(method = "gram",
                                              chunk_size = 400L))
    expect_equal(dim(e_gram), dim(e_dense))
    expect_lt(sin_theta(e_dense, e_gram, npcs - 2L), 1e-4)
    # Singular values match: columns of embeddings are V * d
    expect_equal(sqrt(colSums(e_gram^2)), sqrt(colSums(e_dense^2)),
                 tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("gram matches the dense path without scaling", {
    e_dense <- dense_pca(spe, scale = FALSE)
    e_gram <- agf_pca(spe, scale = FALSE, agf_control = list(method = "gram"))
    expect_lt(sin_theta(e_dense, e_gram, npcs - 2L), 1e-4)
})

test_that("gram matches the dense path with per-group scaling", {
    e_dense <- dense_pca(both, group = "sample")
    e_gram <- agf_pca(both, group = "sample",
                      agf_control = list(method = "gram"))
    expect_lt(sin_theta(e_dense, e_gram, npcs - 2L), 1e-4)
})

test_that("rsvd recovers the leading PCs", {
    e_gram <- agf_pca(spe, agf_control = list(method = "gram"))
    for (grouped in c(FALSE, TRUE)) {
        se <- if (grouped) both else spe
        grp <- if (grouped) "sample" else NULL
        e_ref <- if (grouped) agf_pca(se, group = grp,
                                      agf_control = list(method = "gram"))
                 else e_gram
        e_rsvd <- agf_pca(se, group = grp, agf_control = list(n_iter = 8L))
        expect_lt(sin_theta(e_ref, e_rsvd, 4L), 1e-3)
    }
})

test_that("results do not depend on chunking or worker count", {
    ctrl <- list(n_iter = 2L, chunk_size = 200L)
    e1 <- agf_pca(spe, agf_control = ctrl)
    e2 <- agf_pca(spe, agf_control = modifyList(ctrl,
                                                list(chunk_size = 1500L)))
    expect_equal(e1, e2, tolerance = 1e-8)
    skip_on_os("windows")
    e3 <- agf_pca(spe, agf_control = modifyList(ctrl, list(num_cores = 2L)))
    expect_equal(e1, e3, tolerance = 1e-8)
})

test_that("rsvd stops early with tol and reports diagnostics", {
    out <- suppressMessages(runBanksyPCA(
        spe, assay_name = "counts", use_agf = TRUE, lambda = lambda,
        npcs = npcs, k_geom = k_geom, lazy = TRUE, verbose = FALSE,
        agf_control = list(n_iter = 20L, tol = 0.5)))
    d <- metadata(out)$BANKSY_agf[[sprintf("lam%s", lambda)]]
    expect_equal(d$n_iter, 2L)
    expect_equal(d$passes, d$n_iter + 2L)
    expect_true(d$captured > 0 && d$captured <= 1)
})

test_that("lazy path rejects unsupported M and settings", {
    expect_error(agf_pca(spe, M = 2), "single M of 0 or 1")
    expect_error(runBanksyPCA(spe, assay_name = "counts",
                              use_agf = c(FALSE, TRUE), lazy = TRUE,
                              verbose = FALSE), "single M")
    expect_error(runBanksyPCA(spe, assay_name = "counts", use_agf = TRUE,
                              lazy = TRUE, k_geom = c(10, 15, 20),
                              verbose = FALSE), "k_geom")
    expect_error(agf_pca(spe, agf_control = list(nope = 1)), "unknown")
})

test_that("planBanksyAGF recommends a configuration that fits", {
    p <- planBanksyAGF(1e6, 2000, ram_gb = 64, cores = 8, verbose = FALSE)
    expect_true(p$num_cores >= 1L && p$num_cores <= 8L)
    expect_lt(p$peak_gb, 64)
    expect_warning(planBanksyAGF(1e7, 5000, ram_gb = 512, cores = 8,
                                 verbose = FALSE), "2\\^31")
})

# --- M = 0: chunked path without the AGF -------------------------------------

pca_name0 <- sprintf("PCA_M0_lam%s", lambda)

dense_pca0 <- function(se, ...) {
    ref <- computeBanksy(se, assay_name = "counts", compute_agf = FALSE,
                         k_geom = k_geom[1], verbose = FALSE)
    reducedDim(suppressMessages(runBanksyPCA(
        ref, use_agf = FALSE, lambda = lambda, npcs = npcs, lazy = FALSE,
        seed = 1000, ...)), pca_name0)
}

lazy_pca0 <- function(se, ...) {
    out <- suppressMessages(runBanksyPCA(
        se, assay_name = "counts", use_agf = FALSE, lambda = lambda,
        npcs = npcs, k_geom = k_geom[1], lazy = TRUE, verbose = FALSE, ...))
    list(emb = reducedDim(out, pca_name0), meta = metadata(out))
}

test_that("M = 0 chunks rebuild the BANKSY matrix exactly", {
    ref <- computeBanksy(spe, assay_name = "counts", compute_agf = FALSE,
                         k_geom = k_geom[1], verbose = FALSE)
    z_ref <- unname(as.matrix(getBanksyMatrix(
        ref, M = 0, lambda = lambda, scale = TRUE, verbose = FALSE)))
    locs <- spatialCoords(spe)
    knn0 <- computeNeighbors(locs, k_geom = k_geom[1])
    ctrl <- .agfControl(list(chunk_size = 137L), npcs, NULL)
    prep <- .agfPrepare(counts(spe), knn0, NULL, locs, NULL,
                        scale = TRUE, split_scale = FALSE, ctrl = ctrl,
                        npcs = npcs, seed = NULL, verbose = FALSE)
    expect_equal(prep$F, 2L * nrow(spe))
    expect_equal(.agfFullMatrix(prep, lambda), z_ref, tolerance = 1e-10)
    # The C++ sparse kernel gives the same chunk as the dense path
    xs <- as(counts(spe), "dgCMatrix")
    J <- c(5L, 1L, 300L, 1200L, 77L)
    expect_equal(.agfChunkRaw(xs, prep$mats, J),
                 .agfChunkRaw(counts(spe), prep$mats, J), tolerance = 1e-12)
})

test_that("M = 0 gram matches the dense path and the sparse operator", {
    e_dense <- dense_pca0(spe)
    g <- lazy_pca0(spe, agf_control = list(method = "gram",
                                           chunk_size = 400L))
    expect_equal(dim(g$emb), dim(e_dense))
    expect_lt(sin_theta(e_dense, g$emb, npcs - 2L), 1e-4)
    expect_equal(sqrt(colSums(g$emb^2)), sqrt(colSums(e_dense^2)),
                 tolerance = 1e-6, ignore_attr = TRUE)
    expect_equal(g$meta$BANKSY_agf[[sprintf("lam%s", lambda)]]$method, "gram")
    # Without agf_control$method, M = 0 still takes the sparse operator
    op <- lazy_pca0(spe)
    expect_null(op$meta$BANKSY_agf)
    expect_lt(sin_theta(op$emb, g$emb, npcs - 2L), 1e-4)
})

test_that("M = 0 gram matches the dense path unscaled and per group", {
    expect_lt(sin_theta(dense_pca0(spe, scale = FALSE),
                        lazy_pca0(spe, scale = FALSE,
                                  agf_control = list(method = "gram"))$emb,
                        npcs - 2L), 1e-4)
    expect_lt(sin_theta(dense_pca0(both, group = "sample"),
                        lazy_pca0(both, group = "sample",
                                  agf_control = list(method = "gram"))$emb,
                        npcs - 2L), 1e-4)
})

test_that("M = 0 rsvd recovers the leading PCs", {
    for (grouped in c(FALSE, TRUE)) {
        se <- if (grouped) both else spe
        grp <- if (grouped) "sample" else NULL
        e_ref <- lazy_pca0(se, group = grp,
                           agf_control = list(method = "gram"))$emb
        e_rsvd <- lazy_pca0(se, group = grp,
                            agf_control = list(method = "rsvd",
                                               n_iter = 8L))$emb
        expect_lt(sin_theta(e_ref, e_rsvd, 4L), 1e-3)
    }
})

test_that("planBanksyAGF charges M = 0 less than M = 1", {
    p1 <- planBanksyAGF(1e6, 2000, ram_gb = 64, cores = 8, verbose = FALSE)
    p0 <- planBanksyAGF(1e6, 2000, ram_gb = 64, cores = 8, verbose = FALSE,
                        M = 0)
    expect_lt(p0$per_worker_gb, p1$per_worker_gb)
    expect_lt(p0$fixed_gb, p1$fixed_gb)
})

test_that("parallel per-group neighbour search equals the serial one", {
    skip_on_os("windows")
    locs <- spatialCoords(both)
    gi <- split(seq_len(ncol(both)), both$sample)
    s <- .agfNeighbors(locs, gi, 15L, "kNN_median", num_cores = 1L)
    p <- .agfNeighbors(locs, gi, 15L, "kNN_median", num_cores = 2L)
    expect_equal(p, s)
})

# --- Sparse-block chunks: every storage mode gives the same matrix and PCs ---

# Counts with most entries zero, so the own and H0 blocks are genuinely sparse
sparse_spe <- function(se) {
    x <- counts(se)
    x[x < 12] <- 0
    counts(se) <- as(x, "dgCMatrix")
    se
}

test_that("sparse-block chunks rebuild the BANKSY matrix in every mode", {
    sp <- sparse_spe(spe)
    ref <- computeBanksy(sp, assay_name = "counts", compute_agf = TRUE,
                         k_geom = k_geom, verbose = FALSE)
    locs <- spatialCoords(sp)
    knn <- lapply(k_geom, function(k) computeNeighbors(locs, k_geom = k))
    for (M in 0:1) {
        z_ref <- unname(as.matrix(getBanksyMatrix(
            ref, M = M, lambda = lambda, scale = TRUE, verbose = FALSE)))
        for (mode in list(FALSE, TRUE, NULL)) {
            ctrl <- .agfControl(list(chunk_size = 137L, sparse = mode,
                                     sparse_max_density = 0.5), npcs, NULL)
            prep <- .agfPrepare(counts(sp), knn[[1]],
                                if (M == 1L) knn[[2]], locs, NULL,
                                scale = TRUE, split_scale = FALSE,
                                ctrl = ctrl, npcs = npcs, seed = NULL,
                                verbose = FALSE)
            expect_equal(.agfFullMatrix(prep, lambda), z_ref,
                         tolerance = 1e-10,
                         label = sprintf("M = %d, sparse = %s", M,
                                         format(mode)))
        }
    }
})

test_that("chunk products equal dense products in every mode, with groups", {
    sp <- sparse_spe(spe)
    locs <- spatialCoords(sp)
    knn <- lapply(k_geom, function(k) computeNeighbors(locs, k_geom = k))
    groups <- list(which(locs[, 1] < median(locs[, 1])),
                   which(locs[, 1] >= median(locs[, 1])))
    for (mode in list(FALSE, TRUE)) {
        ctrl <- .agfControl(list(chunk_size = 200L, sparse = mode,
                                 method = "gram"), npcs, NULL)
        prep <- .agfPrepare(counts(sp), knn[[1]], knn[[2]], locs, groups,
                            scale = TRUE, split_scale = TRUE, ctrl = ctrl,
                            npcs = npcs, seed = NULL, verbose = FALSE)
        sc <- .agfScaling(prep, lambda)
        Z <- .agfFullMatrix(prep, lambda)
        set.seed(3)
        Q <- matrix(rnorm(prep$F * 7), prep$F, 7)
        Y <- matrix(0, prep$F, 7)
        A <- matrix(0, prep$n_cells, 7)
        G <- matrix(0, prep$F, prep$F)
        for (J in prep$chunks) {
            b <- .agfBlocks(prep$X, prep$mats, J, prep$s)
            A[J, ] <- .agfChunkProd(b, J, sc, prep$s, Q, Y)
            .agfChunkGram(G, b, J, sc, prep$s)
        }
        .agfGramFinish(G, sc, prep$n_group)
        lab <- sprintf("sparse = %s", format(mode))
        expect_equal(A, crossprod(Z, Q), tolerance = 1e-10, label = lab)
        expect_equal(Y, Z %*% crossprod(Z, Q), tolerance = 1e-10, label = lab)
        expect_equal(G, tcrossprod(Z), tolerance = 1e-10, label = lab)
    }
})

test_that("rsvd and gram give the same PCs in every sparse mode", {
    sp <- sparse_spe(both)
    for (method in c("rsvd", "gram")) {
        e <- lapply(list(FALSE, TRUE), function(mode) agf_pca(
            sp, group = "sample", seed = 7,
            agf_control = list(method = method, chunk_size = 300L,
                               sparse = mode)))
        # 1e-6: sin_theta itself cannot resolve below about sqrt(eps) = 1.5e-8
        expect_lt(sin_theta(e[[1]], e[[2]], npcs), 1e-6)
        e2 <- agf_pca(sp, group = "sample", seed = 7, num_cores = 2L,
                      agf_control = list(method = method, chunk_size = 300L,
                                         sparse = TRUE))
        expect_lt(sin_theta(e[[2]], e2, npcs), 1e-6)
    }
})

test_that("large covariance matrices are passed through files exactly", {
    G <- matrix(rnorm(9), 3, 3)
    path <- local({
        f <- tempfile(fileext = ".bin")
        con <- file(f, "wb"); writeBin(as.vector(G), con); close(con)
        f
    })
    H <- matrix(1, 3, 3)
    expect_equal(.agfGramCollect(list(H, path), 3L), G + 1)
    expect_false(file.exists(path))
})

test_that("statistics merge does not overflow for large groups", {
    a <- list(n = 400000L, mean = 1, m2 = 4, min = 0, max = 2)
    b <- list(n = 400000L, mean = 3, m2 = 4, min = 1, max = 5)
    m <- .agfStatsMerge(a, b)
    expect_true(is.finite(m$m2))
    expect_equal(m$m2, 8 + 4 * 400000 * 400000 / 800000)
})

test_that("threaded chunk kernels equal the serial ones bitwise", {
    X <- as(counts(sparse_spe(both)), "CsparseMatrix")
    set.seed(3)
    W <- Matrix::rsparsematrix(ncol(X), 250, 0.01)
    C <- Matrix::rsparsematrix(ncol(X), 500, 0.01)
    for (nt in c(2L, 4L)) {
        expect_identical(
            agf_sparse_dense_product(X@i, X@p, X@x, nrow(X), W@i, W@p, W@x, 1L, TRUE),
            agf_sparse_dense_product(X@i, X@p, X@x, nrow(X), W@i, W@p, W@x, nt, TRUE))
        expect_identical(
            agf_sparse_dense_modulus(X@i, X@p, X@x, nrow(X), C@i, C@p, C@x, 1L),
            agf_sparse_dense_modulus(X@i, X@p, X@x, nrow(X), C@i, C@p, C@x, nt))
    }
    # the fused modulus equals the old two-step R computation exactly
    P <- agf_sparse_dense_product(X@i, X@p, X@x, nrow(X), C@i, C@p, C@x, 1L, FALSE)
    re <- P[, 1:250]; im <- P[, 251:500]
    expect_identical(sqrt(re * re + im * im),
                     agf_sparse_dense_modulus(X@i, X@p, X@x, nrow(X), C@i, C@p, C@x, 2L))
})

test_that("num_threads, alone and combined with num_cores, gives the same PCs", {
    skip_on_os("windows")
    sp <- sparse_spe(both)
    for (method in c("gram", "rsvd")) {
        run <- function(nc, nt) agf_pca(
            sp, group = "sample", seed = 7, num_cores = nc,
            agf_control = list(method = method, chunk_size = 300L,
                               num_threads = nt))
        e1 <- run(1L, 1L)
        expect_lt(sin_theta(e1, run(1L, 2L), npcs), 1e-6)
        # combined with workers: falls back to one thread per worker (OpenMP
        # is not fork-safe), with a warning, and the same answer
        expect_warning(e3 <- run(2L, 2L), "not fork-safe")
        expect_lt(sin_theta(e1, e3, npcs), 1e-6)
    }
})

test_that("build timings are reported per pass in a single process", {
    r <- suppressMessages(runBanksyPCA(
        sparse_spe(both), assay_name = "counts", use_agf = TRUE,
        lambda = lambda, npcs = npcs, k_geom = k_geom, lazy = TRUE,
        verbose = FALSE, group = "sample",
        agf_control = list(method = "gram", chunk_size = 300L,
                           num_threads = 2L)))
    d <- metadata(r)$BANKSY_agf[[1]]
    expect_true(all(c("stats", "gram", "embed") %in% names(d$build_timings)))
    expect_true(all(d$build_timings <= d$timings[names(d$build_timings)] + 1e-6))
})

test_that("the C++ whole-chunk builder equals the R builder bitwise", {
    sp <- sparse_spe(both)
    X <- as(counts(sp), "CsparseMatrix")
    # direct kernel check on random weights
    set.seed(5)
    n <- ncol(X)
    W0 <- Matrix::rsparsematrix(n, n, 5 / n)
    Cre <- Matrix::rsparsematrix(n, n, 5 / n)
    Cim <- Matrix::rsparsematrix(n, n, 5 / n)
    mats <- list(W0 = W0, Cre = Cre, Cim = Cim)
    J <- sort(sample(n, 200))
    ref <- .agfChunkRaw(X, mats, J)
    for (nt in c(1L, 3L))
        expect_identical(.agfBlocks(X, mats, J, 0L, nt)$H, ref)
    mats0 <- list(W0 = W0)
    expect_identical(.agfBlocks(X, mats0, J, 0L, 2L)$H, .agfChunkRaw(X, mats0, J))
})

test_that("C++ row statistics equal the R ones", {
    set.seed(6)
    H <- matrix(rnorm(3000 * 40), 3000, 40)
    cols <- c(2L, 5L, 9L, 17L, 40L)
    a <- agf_dense_rowstats(H, cols - 1L, 2L)
    b <- .agfStatsChunk(H[, cols, drop = FALSE])
    expect_equal(a$n, b$n)
    for (k in c("mean", "m2", "min", "max")) expect_equal(a[[k]], b[[k]], tolerance = 1e-12)
})
