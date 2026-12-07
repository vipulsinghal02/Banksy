
# Chunked PCA of the BANKSY matrix with the AGF (M = 1)
#
# The lazy operator in lazy.R relies on H0 = X W being linear in X, so its
# products factor as X (W v). The AGF H1 = |X C| is not linear, so no such
# factoring exists. Instead, every pass over the data rebuilds the BANKSY
# matrix Z one chunk of cells at a time: a chunk's columns depend only on the
# expression of those cells and of their spatial neighbours. Z is never
# stored. Two solvers run on top of the chunks:
#
#   rsvd  randomized subspace iteration (Halko, Martinsson & Tropp 2011).
#         n_iter + 3 passes (n_iter + 2 without groups), F x ell working
#         memory. Approximate: leading PCs converge fast, PCs in the flat
#         tail of the spectrum do not.
#   gram  feature covariance Z Z^T accumulated over chunks, then eigen().
#         3 passes, F x F working memory per worker. Exact.
#
# The same machinery runs without the AGF (M = 0) when a chunked solver is
# requested: chunks are then rbind(own, H0) and F = 2 * n_genes. This is the
# exact covariance route (gram) and a randomized one (rsvd) next to the
# sparse-operator irlba path in lazy.R.
#
# F = 3 * n_genes is the number of BANKSY features. Peak memory is the sparse
# inputs (X and three n x n neighbour matrices) plus, per worker, a few dense
# F x chunk_size buffers.
#
# Matches the standard path computeBanksy(M = 1) + getBanksyMatrix(scale =
# TRUE) + runBanksyPCA(lazy = FALSE): H0 = |X W0|, H1 = |X W1 - (X U) s|
# (centred), each row z-scored (sample sd, constant rows set to 0), blocks
# weighted by sqrt(c(1 - lambda, 2 lambda / 3, lambda / 3)).

# Defaults for agf_control in runBanksyPCA
.agfControlDefaults <- function(npcs) {
    list(method = "rsvd",       # "rsvd" or "gram"
         n_iter = 4L,           # power passes (max passes if tol is set)
         oversample = 10L,      # ell = npcs + oversample
         tol = NULL,            # stop early when captured-variance gain < tol
         chunk_size = NULL,     # cells per chunk; NULL derives from memory
         mem_per_worker_gb = 2, # target memory per worker for chunk buffers
         num_cores = 1L,        # parallel workers over chunks (fork, unix)
         num_threads = 1L,      # threads inside each worker: the chunk
                                # builder (OpenMP) and BLAS. Combines with
                                # num_cores: num_cores x num_threads cores in
                                # all; each worker holds one gram matrix
         knn_cores = NULL,      # workers for the per-group neighbour search;
                                # NULL: all cores (its memory is small)
         sparse = NULL,         # keep sparse blocks sparse: NULL (decide from
                                # density), TRUE (own and H0) or FALSE
         sparse_max_density = 0.15, # densest block still treated as sparse
         center = TRUE)         # centre H1 in local neighbourhoods
}

.agfControl <- function(agf_control, npcs, num_cores) {
    ctrl <- .agfControlDefaults(npcs)
    if (!is.null(num_cores)) ctrl$num_cores <- as.integer(num_cores)
    unknown <- setdiff(names(agf_control), names(ctrl))
    if (length(unknown) > 0L)
        stop('unknown agf_control entries: ', paste(unknown, collapse = ', '))
    ctrl[names(agf_control)] <- agf_control
    ctrl$method <- match.arg(ctrl$method, c("rsvd", "gram"))
    ctrl$num_threads <- max(1L, as.integer(ctrl$num_threads))
    # Threads inside forked workers can deadlock: libgomp (OpenMP) is not
    # fork-safe once the main process has run a parallel region, and the
    # same holds for a started BLAS thread pool. Until the workers are made
    # fork-free (e.g. PSOCK or callr), threads are used only without workers.
    if (ctrl$num_cores > 1L && ctrl$num_threads > 1L) {
        warning('agf_control: num_threads > 1 with num_cores > 1 is not ',
                'supported yet (OpenMP is not fork-safe); using ',
                'num_threads = 1 in each of the ', ctrl$num_cores,
                ' workers', call. = FALSE)
        ctrl$num_threads <- 1L
    }
    if (.Platform$OS.type != "unix" && ctrl$num_cores > 1L) {
        warning('agf_control$num_cores > 1 needs fork (unix); using 1')
        ctrl$num_cores <- 1L
    }
    ctrl
}

# lazy = TRUE branch of runBanksyPCA for M = 1, and for M = 0 when a chunked
# solver is requested. M = 0 builds only rbind(own, H0): F = 2 * n_genes, one
# neighbour set (k_geom[1]); the solvers are unchanged.
.runBanksyPCA_agf <- function(se, M = 1L, lambda, npcs, assay_name, scale,
                              group, seed, coord_names, k_geom, spatial_mode,
                              split_scale, num_cores, agf_control, verbose,
                              ...) {
    M <- as.integer(M)
    stopifnot(M %in% c(0L, 1L))
    if (is.null(assay_name)) {
        assay_name <- SummarizedExperiment::assayNames(se)[1]
        if (verbose) message('Using assay: ', assay_name)
    }
    # Not coerced: chunks read X[, cells] from any backend that supports
    # column subsetting (dgCMatrix, base matrix, BPCells, DelayedArray)
    data_own <- assay(se, assay_name)
    locs <- getLocs(se, coord_names)
    if (M == 0L) {
        # Same convention as the sparse-operator path: the mean
        # neighbourhood uses the first k_geom
        k_geom <- k_geom[1L]
    } else {
        if (length(k_geom) == 1L) k_geom <- rep(k_geom, 2L)
        if (length(k_geom) != 2L)
            stop('k_geom must have length 1 or 2 when use_agf = TRUE')
    }
    ctrl <- .agfControl(agf_control, npcs, num_cores)

    if (!is.null(group)) {
        groups_vec <- colData(se)[, group]
        ugroups <- unique(groups_vec)
        group_idx <- lapply(ugroups, function(g) which(g == groups_vec))
        .checkGroupIdx(group_idx)
    } else {
        group_idx <- NULL
    }

    if (verbose) message('Computing neighbors (k_geom = ',
                         paste(k_geom, collapse = ', '), ')')
    t0 <- proc.time()[["elapsed"]]
    knn_cores <- if (is.null(ctrl$knn_cores)) {
        if (.Platform$OS.type == "unix") parallel::detectCores() else 1L
    } else ctrl$knn_cores
    knn <- lapply(k_geom, function(kg)
        .agfNeighbors(locs, group_idx, kg, spatial_mode,
                      num_cores = knn_cores, ...))
    t_neighbors <- proc.time()[["elapsed"]] - t0

    prep <- .agfPrepare(
        data_own, knn[[1]], if (M == 1L) knn[[2]], locs, group_idx,
        scale = scale, split_scale = !is.null(group) && split_scale,
        ctrl = ctrl, npcs = npcs, seed = seed, verbose = verbose)
    rm(knn)

    for (lam in lambda) {
        if (verbose && length(lambda) > 1L)
            message('--- lambda = ', lam, ' ---')
        res <- .agfSolve(prep, lam, npcs, ctrl, verbose)
        res$diagnostics$timings <- c(neighbors = t_neighbors,
                                     res$diagnostics$timings)
        pca_x <- res$embeddings
        colnames(pca_x) <- paste0("PC", seq_len(npcs))
        attr(pca_x, "percentVar") <- 100 * res$d^2 / sum(res$d^2)
        reducedDim(se, sprintf("PCA_M%d_lam%s", M, lam)) <- pca_x
        metadata(se)$BANKSY_agf[[sprintf("lam%s", lam)]] <- res$diagnostics
    }

    metadata(se)$BANKSY_params$lambda <- lambda
    metadata(se)$BANKSY_params$npcs <- npcs
    metadata(se)$BANKSY_params$k_geom <- k_geom
    metadata(se)$BANKSY_params$agf_control <- ctrl
    metadata(se)$BANKSY_params$M <- M
    if (verbose) message('Done.')
    se
}

# kNN over all cells, or per group with indices mapped back to the full
# object. Per-group neighbours equal global ones when samples do not overlap
# in space, and avoid pairing cells across samples when they do. Groups are
# searched in parallel (forked, unix) when num_cores > 1: the search is
# single-threaded, and was most of the run time with many samples.
.agfNeighbors <- function(locs, group_idx, k_geom, spatial_mode,
                          num_cores = 1L, ...) {
    if (is.null(group_idx))
        return(computeNeighbors(locs, spatial_mode = spatial_mode,
                                k_geom = k_geom, verbose = FALSE, ...))
    one <- function(cid) {
        d <- computeNeighbors(locs[cid, , drop = FALSE],
                              spatial_mode = spatial_mode, k_geom = k_geom,
                              verbose = FALSE, ...)
        # rNN_gauss writes 0 as a sentinel index for isolated cells; keep it
        from <- d[["from"]]; to <- d[["to"]]
        from[from > 0] <- cid[from[from > 0]]
        to[to > 0] <- cid[to[to > 0]]
        data.table(from = from, to = to, weight = d[["weight"]],
                   phi = as.numeric(d[["phi"]]))
    }
    nc <- min(as.integer(num_cores), length(group_idx))
    if (nc <= 1L || .Platform$OS.type != "unix") {
        parts <- lapply(group_idx, one)
    } else {
        parts <- parallel::mclapply(group_idx, one, mc.cores = nc,
                                    mc.preschedule = FALSE)
        for (p in parts) {
            if (is.null(p))
                stop('a neighbour-search worker was killed, most likely ',
                     'out of memory: lower num_cores')
            if (inherits(p, 'try-error'))
                stop('a neighbour-search worker failed: ', as.character(p))
        }
    }
    rbindlist(parts)
}

# Neighbour matrices, columns indexed by the receiving cell (as in
# computeHarmonics): H0[, j] = |X W0[, j]|, H1[, j] = |X Cre[, j] + i X Cim[, j]|.
# Centring folds into the coefficients: c_ij = w_ij e^{i phi_ij} - s_j / k_j,
# with s_j the sum of cell j's complex weights and k_j its neighbour count.
.agfWeightMats <- function(knn0, knn1, n_cells, center = TRUE) {
    filt <- function(d) {
        from <- d[["from"]]; to <- d[["to"]]
        ok <- to > 0L & from > 0L
        list(from = from[ok], to = to[ok], w = d[["weight"]][ok],
             phi = as.numeric(d[["phi"]])[ok])
    }
    k0 <- filt(knn0)
    W0 <- sparseMatrix(i = k0$to, j = k0$from, x = k0$w,
                       dims = c(n_cells, n_cells))
    if (is.null(knn1)) return(list(W0 = W0))  # M = 0: no AGF
    k1 <- filt(knn1)
    re <- k1$w * cos(k1$phi)
    im <- k1$w * sin(k1$phi)
    if (center) {
        k_per <- tabulate(k1$from, nbins = n_cells)
        k_per[k_per == 0] <- 1L
        s_re <- as.numeric(rowsum(re, k1$from, reorder = TRUE))
        s_im <- as.numeric(rowsum(im, k1$from, reorder = TRUE))
        # rowsum drops cells with no neighbours; expand to all cells
        has <- sort(unique(k1$from))
        s_re_all <- numeric(n_cells); s_re_all[has] <- s_re
        s_im_all <- numeric(n_cells); s_im_all[has] <- s_im
        re <- re - s_re_all[k1$from] / k_per[k1$from]
        im <- im - s_im_all[k1$from] / k_per[k1$from]
    }
    list(W0 = W0,
         Cre = sparseMatrix(i = k1$to, j = k1$from, x = re,
                            dims = c(n_cells, n_cells)),
         Cim = sparseMatrix(i = k1$to, j = k1$from, x = im,
                            dims = c(n_cells, n_cells)))
}

# Z-order (Morton) key on the first two coordinates. Sorting by it makes each
# chunk a compact patch of tissue, so its neighbours mostly lie inside it and
# each pass reads close to n cells of X rather than n * k.
.mortonKey <- function(locs, bits = 15L) {
    xy <- as.matrix(locs[, seq_len(min(2L, ncol(locs))), drop = FALSE])
    key <- numeric(nrow(xy))
    for (d in seq_len(ncol(xy))) {
        v <- xy[, d]
        r <- range(v)
        s <- if (r[2] > r[1]) (2^bits - 1) / (r[2] - r[1]) else 0
        qd <- as.integer(floor((v - r[1]) * s))
        for (b in 0:(bits - 1L))
            key <- key + bitwAnd(bitwShiftR(qd, b), 1L) *
                2^(ncol(xy) * b + d - 1L)
    }
    key
}

.agfChunks <- function(locs, chunk_size, cell_group = NULL) {
    n <- nrow(locs)
    key <- .mortonKey(locs)
    ord <- if (is.null(cell_group)) order(key) else order(cell_group, key)
    unname(split(ord, ceiling(seq_len(n) / chunk_size)))
}

# Rows the chunk solvers can multiply: dgCMatrix and base matrix pass through,
# other backends (BPCells, DelayedArray) are realized per chunk.
.agfAsChunk <- function(x) {
    if (is.matrix(x) || inherits(x, 'dgCMatrix')) x else as(x, 'dgCMatrix')
}

# Raw (unscaled) BANKSY columns for cells J: rbind(own, H0, H1), F x |J|;
# rbind(own, H0) when mats has no AGF coefficients (M = 0).
.agfChunkRaw <- function(X, mats, J) {
    nj <- length(J)
    agf <- !is.null(mats$Cre)
    W <- if (agf) cbind(mats$W0[, J, drop = FALSE],
                        mats$Cre[, J, drop = FALSE],
                        mats$Cim[, J, drop = FALSE])
         else mats$W0[, J, drop = FALSE]
    if (inherits(X, 'dgCMatrix')) {
        # In-memory sparse X: scatter-add each neighbour's nonzeros straight
        # into a dense result (C++). Work scales with nnz, not with g.
        P <- agf_sparse_dense_product(X@i, X@p, X@x, nrow(X),
                                      W@i, W@p, W@x, 1L, FALSE)
        own <- as.matrix(X[, J, drop = FALSE])
    } else {
        # Other backends (base matrix, BPCells, DelayedArray): realize the
        # neighbour slice densely. dense %*% sparse beats Matrix's
        # sparse %*% sparse, whose result is nearly dense anyway
        nb <- sort.int(unique.default(c(J, W@i + 1L)))
        W <- W[nb, , drop = FALSE]
        Xn <- as.matrix(.agfAsChunk(X[, nb, drop = FALSE]))
        P <- as.matrix(Xn %*% W)
        own <- Xn[, match(J, nb), drop = FALSE]
    }
    # abs() as in computeHarmonics; a no-op for non-negative X
    h0 <- abs(P[, seq_len(nj), drop = FALSE])
    if (agf) {
        re <- P[, nj + seq_len(nj), drop = FALSE]
        im <- P[, 2L * nj + seq_len(nj), drop = FALSE]
        out <- rbind(own, h0, sqrt(re * re + im * im))
    } else {
        out <- rbind(own, h0)
    }
    dimnames(out) <- NULL
    out
}

# Z for cells J: d * (raw - mu), with per-group mu and d under split scaling.
# d already carries the lambda block weight, and is 0 for constant rows.
.agfChunkScaled <- function(R, J, sc) {
    if (ncol(sc$mu) == 1L) return(sc$d[, 1] * (R - sc$mu[, 1]))
    gj <- sc$cell_group[J]
    for (g in unique(gj)) {
        cols <- which(gj == g)
        R[, cols] <- sc$d[, g] * (R[, cols, drop = FALSE] - sc$mu[, g])
    }
    R
}

# --- Sparse-block chunks ----------------------------------------------------
# A chunk's raw BANKSY columns rbind(own, H0[, H1]) are held as a sparse prefix
# S (rows 1..s) and a dense remainder H (rows s+1..F). s is 0 (all dense),
# n_genes (own sparse) or 2 * n_genes (own and H0 sparse); see .agfSparseRows.
# The own block has the sparsity of X; H0 = X W0 has at most k times as many
# nonzeros. H1 = |X C| is dense. Products with Z = D (R - mu 1^T) are formed
# from S and H directly, with the centring as rank-one corrections, so the
# sparse rows are never densified: their cost scales with nnz, not n_genes.

.agfBlocks <- function(X, mats, J, s, nt = 1L) {
    g <- nrow(X)
    nj <- length(J)
    agf <- !is.null(mats$Cre)
    if (s == 0L && inherits(X, 'dgCMatrix')) {
        # All rows dense and X in memory: build the whole chunk in C++, from
        # the CSC slots, without R-level subsetting (bitwise the same result)
        e <- integer(0)
        H <- agf_build_dense(X@i, X@p, X@x, g, J - 1L,
                             mats$W0@i, mats$W0@p, mats$W0@x,
                             if (agf) mats$Cre@i else e, if (agf) mats$Cre@p else e,
                             if (agf) mats$Cre@x else numeric(0),
                             if (agf) mats$Cim@i else e, if (agf) mats$Cim@p else e,
                             if (agf) mats$Cim@x else numeric(0), agf, nt)
        return(list(S = NULL, H = H))
    }
    W0 <- mats$W0[, J, drop = FALSE]
    C <- if (agf) cbind(mats$Cre[, J, drop = FALSE],
                        mats$Cim[, J, drop = FALSE])
    if (inherits(X, 'dgCMatrix')) {
        Xs <- X
        own <- X[, J, drop = FALSE]
    } else {
        # other backends: realize only the chunk and its neighbours, sparse
        nb <- sort.int(unique.default(c(J, W0@i + 1L, if (agf) C@i + 1L)))
        Xs <- .agfAsChunk(X[, nb, drop = FALSE])
        if (!inherits(Xs, 'dgCMatrix'))
            Xs <- as(as(Xs, 'CsparseMatrix'), 'generalMatrix')
        W0 <- W0[nb, , drop = FALSE]
        if (agf) C <- C[nb, , drop = FALSE]
        own <- Xs[, match(J, nb), drop = FALSE]
    }
    dense <- list()
    if (s < g) dense$own <- as.matrix(own)
    if (s >= 2L * g) {
        H0 <- Xs %*% W0
        H0@x <- abs(H0@x)      # as computeHarmonics; a no-op for X >= 0
    } else {
        dense$h0 <- agf_sparse_dense_product(Xs@i, Xs@p, Xs@x, g,
                                             W0@i, W0@p, W0@x, nt, TRUE)
    }
    if (agf) {
        dense$h1 <- agf_sparse_dense_modulus(Xs@i, Xs@p, Xs@x, g,
                                             C@i, C@p, C@x, nt)
    }
    S <- if (s == 0L) NULL else if (s == g) own else rbind(own, H0)
    if (!is.null(S)) dimnames(S) <- NULL
    H <- if (length(dense)) do.call(rbind, unname(dense)) else NULL
    if (!is.null(H)) dimnames(H) <- NULL
    list(S = S, H = H)
}

# Dense raw columns from blocks (tests and small data)
.agfBlocksDense <- function(b) rbind(if (!is.null(b$S)) as.matrix(b$S), b$H)

# Rows kept sparse: the own block when its density is below
# sparse_max_density, and H0 too when it also is. Measured on one chunk.
.agfSparseRows <- function(X, mats, J, ctrl) {
    g <- nrow(X)
    if (isFALSE(ctrl$sparse)) return(0L)
    if (isTRUE(ctrl$sparse)) return(2L * g)
    b <- .agfBlocks(X, mats, J, 2L * g)
    cells <- g * length(J)
    d_own <- sum(b$S@i < g) / cells
    d_h0 <- sum(b$S@i >= g) / cells
    thr <- ctrl$sparse_max_density
    if (d_own >= thr) 0L else if (d_h0 >= thr) g else 2L * g
}

# The stat groups present in chunk J, with their columns
.agfGroupsIn <- function(J, cell_group) {
    if (is.null(cell_group)) return(list(list(g = 1L, cols = seq_along(J))))
    gj <- cell_group[J]
    lapply(unique(gj), function(g) list(g = g, cols = which(gj == g)))
}

# diag(d) %*% S for a dgCMatrix, without changing its pattern
.agfScaleRows <- function(S, d) {
    S@x <- S@x * d[S@i + 1L]
    S
}

# A = Z_J^T Q (|J| x k), and Y += Z_J A in place when Y is given. With
# raw = TRUE, Z_J is replaced by the unscaled, uncentred R_J.
.agfChunkProd <- function(b, J, sc, s, Q, Y = NULL, raw = FALSE, nt = 1L) {
    F <- nrow(Q)
    k <- ncol(Q)
    if (s == 0L && !raw) {
        # All rows dense: scale a copy of the chunk (b is not changed), then
        # one BLAS product each way; the centring is a rank-one term per group
        gid <- if (is.null(sc$cell_group)) integer(length(J))
               else as.integer(sc$cell_group[J]) - 1L
        H <- agf_scale_cols_by_group(b$H, sc$d, gid, nt)
        mq <- crossprod(sc$d * sc$mu, Q)            # n_groups x k
        A <- crossprod(H, Q) - mq[gid + 1L, , drop = FALSE]
        if (!is.null(Y)) {
            ug <- sort(unique(gid)) + 1L
            cs <- rowsum(A, gid + 1L, reorder = TRUE)  # groups x k, sorted
            delta <- H %*% A -
                (sc$d[, ug, drop = FALSE] * sc$mu[, ug, drop = FALSE]) %*% cs
            agf_add_inplace(Y, delta)
        }
        return(A)
    }
    iS <- seq_len(s)
    iH <- if (s < F) (s + 1L):F else integer(0)
    QS <- Q[iS, , drop = FALSE]
    QH <- Q[iH, , drop = FALSE]
    A <- matrix(0, length(J), k)
    groups <- if (raw) .agfGroupsIn(J, NULL) else .agfGroupsIn(J, sc$cell_group)
    for (gr in groups) {
        cols <- gr$cols
        if (!raw) {
            d <- sc$d[, gr$g]
            mt <- d * sc$mu[, gr$g]
        }
        St <- if (s > 0L) {
            x <- b$S[, cols, drop = FALSE]
            if (raw) x else .agfScaleRows(x, d[iS])
        }
        Ht <- if (length(iH)) {
            x <- b$H[, cols, drop = FALSE]
            if (raw) x else d[iH] * x
        }
        Ag <- matrix(0, length(cols), k)
        if (!is.null(St)) Ag <- Ag + as.matrix(crossprod(St, QS))
        if (!is.null(Ht)) Ag <- Ag + crossprod(Ht, QH)
        if (!raw) Ag <- sweep(Ag, 2L, drop(crossprod(mt, Q)))
        A[cols, ] <- Ag
        if (!is.null(Y)) {
            delta <- rbind(if (!is.null(St)) as.matrix(St %*% Ag),
                           if (!is.null(Ht)) Ht %*% Ag)
            if (!raw) delta <- delta - tcrossprod(mt, colSums(Ag))
            agf_add_inplace(Y, delta)
        }
    }
    A
}

# lower(G) += sum over the chunk's columns of z z^T without the centring:
# (D R)(D R)^T, per stat group. The centring, - sum_g n_g mu~_g mu~_g^T with
# mu~ = D mu, is applied once at the end (.agfGramFinish).
.agfChunkGram <- function(G, b, J, sc, s, nt = 1L) {
    F <- nrow(G)
    if (s == 0L) {
        # All rows dense: scale each column by its group's d (a new buffer;
        # b is not changed), then one rank-|J| update
        grp <- if (is.null(sc$cell_group)) integer(length(J))
               else as.integer(sc$cell_group[J]) - 1L
        agf_syrk_lower(G, agf_scale_cols_by_group(b$H, sc$d, grp, nt), 0L, 1)
        return(invisible(G))
    }
    iS <- seq_len(s)
    iH <- if (s < F) (s + 1L):F else integer(0)
    for (gr in .agfGroupsIn(J, sc$cell_group)) {
        d <- sc$d[, gr$g]
        cols <- gr$cols
        St <- NULL
        if (s > 0L) {
            St <- .agfScaleRows(b$S[, cols, drop = FALSE], d[iS])
            agf_gram_sparse_lower(G, St@i, St@p, St@x)
        }
        if (length(iH)) {
            Ht <- d[iH] * b$H[, cols, drop = FALSE]
            agf_syrk_lower(G, Ht, s, 1)
            if (!is.null(St)) agf_gram_cross_lower(G, St@i, St@p, St@x, Ht, s)
        }
    }
    invisible(G)
}

.agfGramFinish <- function(G, sc, n_group) {
    B <- sweep(sc$d * sc$mu, 2L, sqrt(n_group), `*`)
    agf_syrk_lower(G, B, 0L, -1)
    agf_symmetrize_lower(G)
    invisible(G)
}

# Feature statistics of a chunk's columns cols (raw), for the Chan merge
.agfStatsBlocks <- function(b, cols, s, nt = 1L) {
    n <- as.double(length(cols))   # double: n_a * n_b overflows integer
    if (s == 0L && !is.null(b$H))
        return(agf_dense_rowstats(b$H, as.integer(cols) - 1L, nt))
    out <- list(n = n, mean = NULL, m2 = NULL, min = NULL, max = NULL)
    if (s > 0L) {
        S <- b$S[, cols, drop = FALSE]
        rs <- agf_csc_rowstats(S@i, S@p, S@x, nrow(S), ncol(S))
        mu <- rs$sum / n
        out$mean <- mu
        out$m2 <- pmax(rs$sumsq - rs$sum * mu, 0)
        out$min <- rs$min
        out$max <- rs$max
    }
    if (!is.null(b$H)) {
        st <- .agfStatsChunk(b$H[, cols, drop = FALSE])
        out$mean <- c(out$mean, st$mean)
        out$m2 <- c(out$m2, st$m2)
        out$min <- c(out$min, st$min)
        out$max <- c(out$max, st$max)
    }
    out
}

# Fold step(acc, J, t) over the chunks, starting each worker from init().
# Accumulators are updated in place where possible (agf_add_inplace and the
# gram kernels), so a worker produces little garbage: a young-generation
# collection after each chunk frees it, and no full collection is needed (a
# full one would mark, and so copy-on-write, the whole inherited heap of the
# main process). Workers stop if the main process has died, so an
# out-of-memory kill of the main process leaves no orphans. Returns the
# workers' results, finished by finish(), as a list; merge them with merge().
.agfReduceChunks <- function(chunks, init, step, num_cores = 1L,
                             finish = identity, merge = NULL,
                             num_threads = 1L) {
    master <- Sys.getpid()
    run <- function(ts, forked) {
        # BLAS threads for this process (a forked worker sets its own after
        # the fork, so the main process's BLAS pool is never used across it)
        # Forked workers always set it (to 1 by default), so that k workers do
        # not each start a BLAS pool as large as the machine
        if (forked || num_threads > 1L) {
            old <- agf_blas_threads(num_threads)
            if (!forked && old > 0L) on.exit(agf_blas_threads(old), add = TRUE)
        }
        acc <- init()
        for (t in ts) {
            if (forked && !isTRUE(tools::pskill(master, 0L)))
                tools::pskill(Sys.getpid(), tools::SIGKILL)
            acc <- step(acc, chunks[[t]], t)
            gc(verbose = FALSE, full = FALSE)
        }
        if (forked) finish(acc) else acc
    }
    if (num_cores <= 1L || length(chunks) == 1L) {
        parts <- list(run(seq_along(chunks), FALSE))
    } else {
        shares <- split(seq_along(chunks),
                        rep_len(seq_len(num_cores), length(chunks)))
        parts <- parallel::mclapply(shares, run, forked = TRUE,
                                    mc.cores = num_cores,
                                    mc.preschedule = TRUE)
        for (p in parts) {
            if (is.null(p))
                stop('a chunk worker was killed, most likely out of memory: ',
                     'lower agf_control$chunk_size or num_cores')
            if (inherits(p, 'try-error'))
                stop('a chunk worker failed: ', as.character(p))
        }
    }
    if (is.null(merge)) return(parts)
    Reduce(merge, parts)
}

# Workers return F x F matrices through files when they are large, so the
# main process never holds more than one of them besides the sum
.agfGramToFile <- function(G) {
    if (as.double(nrow(G))^2 * 8 < 2e9) return(G)
    path <- tempfile('agf_gram_', fileext = '.bin')
    con <- file(path, 'wb')
    on.exit(close(con))
    writeBin(as.vector(G), con)
    path
}

.agfGramCollect <- function(parts, F) {
    G <- NULL
    for (p in parts) {
        if (is.character(p)) {
            con <- file(p, 'rb')
            if (is.null(G)) {
                G <- matrix(readBin(con, 'double', n = F * F), F, F)
            } else {
                bc <- max(1L, floor(2.5e8 / F))   # about 2 GB per block
                for (c0 in seq(0L, F - 1L, by = bc)) {
                    k <- min(bc, F - c0)
                    agf_add_cols_inplace(G, readBin(con, 'double', n = F * k), c0)
                }
            }
            close(con)
            unlink(p)
        } else if (is.null(G)) {
            G <- p
        } else {
            agf_add_inplace(G, p)
        }
    }
    G
}

.agfStatsMerge <- function(a, b) {
    if (is.null(a)) return(b)
    if (is.null(b)) return(a)
    # counts as doubles: a$n * b$n exceeds .Machine$integer.max for groups
    # of a few hundred thousand cells (Visium HD: 393,543 bins per sample)
    n <- as.double(a$n) + as.double(b$n)
    delta <- b$mean - a$mean
    list(n = n,
         mean = a$mean + delta * (b$n / n),
         m2 = a$m2 + b$m2 + delta * delta * (as.double(a$n) * b$n / n),
         min = pmin(a$min, b$min), max = pmax(a$max, b$max))
}

.agfStatsChunk <- function(R) {
    mu <- rowMeans(R)
    list(n = as.double(ncol(R)), mean = mu, m2 = rowSums((R - mu)^2),
         min = MatrixGenerics::rowMins(R), max = MatrixGenerics::rowMaxs(R))
}

# Starting block for the subspace iteration: Gaussian. With a seed, drawn
# from the caller's RNG after set.seed(seed). Without one, drawn from a fixed
# seed and the caller's RNG state is restored, so the result is reproducible
# without side effects (as in the lazy path).
.agfStartBlock <- function(F, ell, seed) {
    if (!is.null(seed)) {
        verbose.seed(seed)
        return(matrix(stats::rnorm(F * ell), F, ell))
    }
    genv <- globalenv()
    old <- if (exists('.Random.seed', envir = genv, inherits = FALSE))
        get('.Random.seed', envir = genv) else NULL
    on.exit(if (is.null(old)) rm('.Random.seed', envir = genv)
            else assign('.Random.seed', old, envir = genv))
    set.seed(1L)
    matrix(stats::rnorm(F * ell), F, ell)
}

# Everything that does not depend on lambda: neighbour matrices, chunks,
# feature statistics and (without groups) the raw start product.
.agfPrepare <- function(X, knn0, knn1, locs, group_idx, scale, split_scale,
                        ctrl, npcs, seed, verbose) {
    n_genes <- nrow(X)
    n_cells <- ncol(X)
    M <- if (is.null(knn1)) 0L else 1L
    n_blocks <- M + 2L                     # own, H0 (, H1)
    F <- n_blocks * n_genes
    ell <- as.integer(min(npcs + ctrl$oversample, F, n_cells))
    if (npcs >= min(F, n_cells))
        stop('npcs must be < min(', n_blocks, ' * n_genes, n_cells)')

    cell_group <- NULL
    if (!is.null(group_idx)) {
        cell_group <- integer(n_cells)
        for (g in seq_along(group_idx)) cell_group[group_idx[[g]]] <- g
    }
    # Per-group statistics only when scaling per group; otherwise the whole
    # dataset is one group (also for scale = FALSE, where the standard path
    # centres globally inside irlba)
    stat_group <- if (scale && split_scale) cell_group else NULL
    n_stat_groups <- if (is.null(stat_group)) 1L else length(group_idx)

    chunk_size <- ctrl$chunk_size
    if (is.null(chunk_size)) {
        # About five dense F x chunk buffers live at once in a worker
        chunk_size <- floor(ctrl$mem_per_worker_gb * 1e9 / (5 * 8 * F))
        chunk_size <- max(500L, min(as.integer(chunk_size), 50000L))
    }
    chunk_size <- as.integer(min(chunk_size, n_cells))
    .agfCheckMemory(X, n_cells, n_genes, npcs, ctrl, chunk_size, knn0, knn1)
    chunks <- .agfChunks(locs, chunk_size, cell_group)
    if (verbose) message('BANKSY M = ', M, ' (chunked): ', n_cells,
                         ' cells, ', F,
                         ' features, ', length(chunks), ' chunks of <= ',
                         chunk_size, ' cells, ', ctrl$num_cores, ' worker(s)')

    mats <- .agfWeightMats(knn0, knn1, n_cells, center = ctrl$center)
    s_rows <- .agfSparseRows(X, mats, chunks[[1]], ctrl)
    if (verbose) message('  sparse rows: ', s_rows, ' of ', F,
                         c(' (all dense)', ' (own expression)',
                           ' (own expression and neighbour mean)')[
                               1L + (s_rows >= n_genes) + (s_rows >= 2L * n_genes)])

    # Pass 1: statistics. Without per-group scaling, the same pass also
    # accumulates T = sum_J R_J (R_J^T P) for a fixed block P, from which the
    # start product Z Z^T (.) follows for every lambda without another pass
    merge_start <- ctrl$method == "rsvd" && n_stat_groups == 1L
    P <- if (merge_start) .agfStartBlock(F, ell, seed) else NULL
    nt <- ctrl$num_threads
    tm <- new.env()
    tm$build <- 0
    t0 <- proc.time()[["elapsed"]]
    acc <- .agfReduceChunks(chunks,
        init = function() list(st = vector('list', n_stat_groups),
                               T = if (merge_start) matrix(0, F, ell)),
        step = function(acc, J, t) {
            tb <- proc.time()[["elapsed"]]
            b <- .agfBlocks(X, mats, J, s_rows, nt)
            tm$build <- tm$build + proc.time()[["elapsed"]] - tb
            gj <- if (is.null(stat_group)) rep(1L, length(J)) else stat_group[J]
            for (g in unique(gj))
                acc$st[[g]] <- .agfStatsMerge(
                    acc$st[[g]], .agfStatsBlocks(b, which(gj == g), s_rows, nt))
            if (merge_start)
                .agfChunkProd(b, J, NULL, s_rows, P, acc$T, raw = TRUE)
            acc
        }, num_cores = ctrl$num_cores,
        merge = function(a, b) {
            if (merge_start) agf_add_inplace(a$T, b$T)
            list(st = Map(.agfStatsMerge, a$st, b$st), T = a$T)
        }, num_threads = nt)
    t_stats <- proc.time()[["elapsed"]] - t0
    # Build time is only seen in the main process (not in forked workers)
    t_stats_build <- if (ctrl$num_cores <= 1L) tm$build else NA_real_
    if (verbose) message(sprintf('  pass 1 (statistics%s): %.1fs',
                                 if (merge_start) ' + start' else '', t_stats))

    st <- acc$st
    mu <- vapply(st, `[[`, numeric(F), 'mean')
    if (!is.matrix(mu)) mu <- matrix(mu, ncol = 1L)
    if (scale) {
        sdv <- vapply(st, function(s) sqrt(s$m2 / (s$n - 1)), numeric(F))
        if (!is.matrix(sdv)) sdv <- matrix(sdv, ncol = 1L)
        const <- vapply(st, function(s) s$max == s$min, logical(F))
        if (!is.matrix(const)) const <- matrix(const, ncol = 1L)
        inv_sd <- ifelse(const, 0, 1 / sdv)
    } else {
        inv_sd <- matrix(1, F, ncol(mu))
    }

    list(X = X, mats = mats, chunks = chunks, chunk_size = chunk_size,
         mu = mu, inv_sd = inv_sd, m2 = vapply(st, `[[`, numeric(F), 'm2'),
         cell_group = stat_group, n_genes = n_genes, n_cells = n_cells,
         M = M, F = F, ell = ell, seed = seed, scale = scale,
         T = acc$T, P = P, n_total = n_cells, t_stats = t_stats,
         t_stats_build = t_stats_build,
         s = s_rows, n_group = vapply(st, `[[`, numeric(1), 'n'),
         gene_names = rownames(X), cell_names = colnames(X))
}

.agfScaling <- function(prep, lambda) {
    # Block weights sqrt(c(1 - lambda, lambda)) for M = 0, and
    # sqrt(c(1 - lambda, 2 lambda / 3, lambda / 3)) for M = 1
    a <- rep(getLambdas(lambda, n_harmonics = prep$M + 1L),
             each = prep$n_genes)
    list(mu = prep$mu, d = a * prep$inv_sd, cell_group = prep$cell_group)
}

# Sum of the top-p eigenvalues of Q^T Z Z^T Q = Q^T Y: the variance the
# current subspace captures in its best p directions
.agfCaptured <- function(Q, Y, p) {
    M <- crossprod(Q, Y)
    ev <- eigen((M + t(M)) / 2, symmetric = TRUE, only.values = TRUE)$values
    sum(ev[seq_len(p)])
}

.agfOrth <- function(Y) qr.Q(qr(Y))

.agfSolve <- function(prep, lambda, npcs, ctrl, verbose) {
    sc <- .agfScaling(prep, lambda)
    X <- prep$X; mats <- prep$mats; chunks <- prep$chunks
    F <- prep$F; s_rows <- prep$s
    nt <- ctrl$num_threads
    nc <- ctrl$num_cores
    # Time spent building chunks, per pass (main process only: forked
    # workers' clocks are not returned, so with num_cores > 1 it is NA)
    tm <- new.env()
    tm$build <- 0
    blocks <- function(J) {
        tb <- proc.time()[["elapsed"]]
        b <- .agfBlocks(X, mats, J, s_rows, nt)
        tm$build <- tm$build + proc.time()[["elapsed"]] - tb
        b
    }
    built <- function() {
        v <- if (nc <= 1L) tm$build else NA_real_
        tm$build <- 0
        v
    }
    build_t <- c(stats = prep$t_stats_build)
    # Total variance of Z, from the statistics (for diagnostics)
    total_ss <- sum(sc$d^2 * prep$m2)
    timings <- c(stats = prep$t_stats)
    # One pass of Y = Z Z^T Q, accumulated in place
    power <- function(Q) .agfReduceChunks(chunks,
        init = function() matrix(0, F, ncol(Q)),
        step = function(Y, J, t) {
            .agfChunkProd(blocks(J), J, sc, s_rows, Q, Y, nt = nt)
            Y
        }, num_cores = nc, num_threads = nt,
        merge = function(a, b) { agf_add_inplace(a, b); a })
    # One pass of the rows Z_J^T Q of every chunk, with their Gram matrix
    project <- function(Q) .agfReduceChunks(chunks,
        init = function() list(G = matrix(0, ncol(Q), ncol(Q)),
                               C = list(), J = list()),
        step = function(acc, J, t) {
            C <- .agfChunkProd(blocks(J), J, sc, s_rows, Q, nt = nt)
            list(G = acc$G + crossprod(C), C = c(acc$C, list(C)),
                 J = c(acc$J, list(J)))
        }, num_cores = nc, num_threads = nt,
        merge = function(a, b) list(G = a$G + b$G, C = c(a$C, b$C),
                                    J = c(a$J, b$J)))
    assemble <- function(fin, R) {
        emb <- matrix(0, prep$n_cells, ncol(R))
        for (i in seq_along(fin$J)) emb[fin$J[[i]], ] <- fin$C[[i]] %*% R
        emb
    }

    if (ctrl$method == "gram") {
        t0 <- proc.time()[["elapsed"]]
        G <- .agfGramCollect(.agfReduceChunks(chunks,
            init = function() matrix(0, F, F),
            step = function(G, J, t) {
                .agfChunkGram(G, blocks(J), J, sc, s_rows, nt)
                G
            }, num_cores = nc, num_threads = nt,
            finish = .agfGramToFile), F)
        build_t["gram"] <- built()
        .agfGramFinish(G, sc, prep$n_group)
        eg <- .agfTopEigen(G, npcs)
        rm(G)
        V <- eg$vectors
        d <- sqrt(pmax(eg$values, 0))
        timings["gram"] <- proc.time()[["elapsed"]] - t0
        if (verbose) message(sprintf('  pass 2 (covariance): %.1fs',
                                     timings[["gram"]]))
        t0 <- proc.time()[["elapsed"]]
        emb <- assemble(project(V), diag(npcs))
        timings["embed"] <- proc.time()[["elapsed"]] - t0
        build_t["embed"] <- built()
        if (verbose) message(sprintf('  pass 3 (embeddings): %.1fs',
                                     timings[["embed"]]))
        diagnostics <- list(method = "gram", passes = 3L,
                            captured = sum(d^2) / total_ss,
                            timings = timings, build_timings = build_t)
        return(.agfResult(prep, emb, V, d, diagnostics))
    }

    # rsvd. Start: Y = Z Z^T Q0. Merged into pass 1 when possible:
    # Z Z^T (D^-1 P) = D (T - n mu mu^T P) with D = diag(d), i.e. a start
    # block D^-1 P that is as random as P itself.
    t0 <- proc.time()[["elapsed"]]
    if (!is.null(prep$T)) {
        Y <- sc$d[, 1] * (prep$T - prep$n_total *
                              tcrossprod(prep$mu[, 1], crossprod(prep$P, prep$mu[, 1])))
        passes <- 1L
    } else {
        Y <- power(.agfOrth(.agfStartBlock(prep$F, prep$ell, prep$seed)))
        passes <- 2L
        timings["start"] <- proc.time()[["elapsed"]] - t0
        build_t["start"] <- built()
        if (verbose) message(sprintf('  pass 2 (start): %.1fs',
                                     timings[["start"]]))
    }

    # Power passes, with the free captured-variance monitor
    captured <- numeric(0)
    gain <- numeric(0)
    it <- 0L
    while (it < ctrl$n_iter) {
        it <- it + 1L
        Q <- .agfOrth(Y)
        t0 <- proc.time()[["elapsed"]]
        Y <- power(Q)
        passes <- passes + 1L
        timings[paste0("power", it)] <- proc.time()[["elapsed"]] - t0
        build_t[paste0("power", it)] <- built()
        captured[it] <- .agfCaptured(Q, Y, npcs) / total_ss
        gain[it] <- if (it > 1L)
            (captured[it] - captured[it - 1L]) / captured[it] else NA_real_
        if (verbose) message(sprintf(
            '  pass %d (power %d): %.1fs, captured %.4f%s', passes, it,
            timings[[paste0("power", it)]], captured[it],
            if (it > 1L) sprintf(', gain %.2e', gain[it]) else ''))
        if (!is.null(ctrl$tol) && it > 1L && gain[it] < ctrl$tol) break
    }

    # Final pass: Rayleigh-Ritz on span(Q). C_J = Z_J^T Q is the chunk's
    # rows of B^T; G = B B^T = sum_J C_J^T C_J.
    Q <- .agfOrth(Y)
    t0 <- proc.time()[["elapsed"]]
    fin <- project(Q)
    passes <- passes + 1L
    timings["final"] <- proc.time()[["elapsed"]] - t0
    build_t["final"] <- built()
    eg <- eigen(fin$G, symmetric = TRUE)
    Ut <- eg$vectors[, seq_len(npcs), drop = FALSE]
    d <- sqrt(pmax(eg$values[seq_len(npcs)], 0))
    emb <- assemble(fin, Ut)
    if (verbose) message(sprintf('  pass %d (final): %.1fs, captured %.4f',
                                 passes, timings[["final"]],
                                 sum(d^2) / total_ss))
    diagnostics <- list(method = "rsvd", passes = passes, n_iter = it,
                        ell = prep$ell, captured_trace = captured,
                        gain_trace = gain, captured = sum(d^2) / total_ss,
                        sv_ritz = sqrt(pmax(eg$values, 0)),
                        timings = timings, build_timings = build_t)
    .agfResult(prep, emb, Q %*% Ut, d, diagnostics)
}

# Top-k eigenpairs of a symmetric PSD matrix. A full eigen() is O(F^3) and
# dominates for thousands of features; a converged partial solver gives the
# same leading pairs.
.agfTopEigen <- function(G, k) {
    if (nrow(G) <= 3000L) {
        eg <- eigen(G, symmetric = TRUE)
        return(list(values = eg$values[seq_len(k)],
                    vectors = eg$vectors[, seq_len(k), drop = FALSE]))
    }
    # For PSD G the singular vectors are the eigenvectors
    sv <- irlba::irlba(G, nv = k, nu = k, tol = 1e-10, maxit = 5000L,
                       work = k + 20L)
    list(values = sv$d, vectors = sv$v)
}

.agfResult <- function(prep, emb, loadings, d, diagnostics) {
    # Fix each PC's sign (largest-magnitude loading positive), so results do
    # not depend on summation order, chunking or worker count
    flip <- sign(loadings[cbind(apply(abs(loadings), 2, which.max),
                                seq_len(ncol(loadings)))])
    flip[flip == 0] <- 1
    loadings <- sweep(loadings, 2, flip, `*`)
    emb <- sweep(emb, 2, flip, `*`)
    diagnostics$chunk_size <- prep$chunk_size
    diagnostics$sparse_rows <- prep$s
    diagnostics$n_chunks <- length(prep$chunks)
    gn <- prep$gene_names
    if (is.null(gn)) gn <- paste0("gene", seq_len(prep$n_genes))
    rownames(emb) <- prep$cell_names
    rownames(loadings) <- c(gn, paste0(gn, "_H0"),
                            if (prep$M == 1L) paste0(gn, "_H1"))
    colnames(emb) <- colnames(loadings) <- paste0("PC", seq_len(ncol(emb)))
    list(embeddings = emb, loadings = loadings, d = d,
         diagnostics = diagnostics)
}

# Full scaled BANKSY matrix assembled from chunks. Small data only: used by
# the tests to check chunk recomputation against getBanksyMatrix.
.agfFullMatrix <- function(prep, lambda) {
    sc <- .agfScaling(prep, lambda)
    Z <- matrix(0, prep$F, prep$n_cells)
    for (J in prep$chunks)
        Z[, J] <- .agfChunkScaled(
            .agfBlocksDense(.agfBlocks(prep$X, prep$mats, J, prep$s)), J, sc)
    Z
}

# --- Memory model and resource planning -----------------------------------

# Bytes of the pieces of a lazy AGF run (see planBanksyAGF for the model)
.agfMemoryModel <- function(n_cells, n_genes, density, k_geom, npcs,
                            oversample, x_on_disk, method, M = 1L) {
    F <- (M + 2) * n_genes
    ell <- npcs + oversample
    if (length(k_geom) == 1L) k_geom <- rep(k_geom, 2L)
    # dgCMatrix: 8 (value) + 4 (row index) bytes per nonzero
    x <- if (x_on_disk) 0 else 12 * density * n_genes * n_cells
    # W0, plus Cre and Cim with the AGF
    nbr <- 12 * n_cells * (k_geom[1] + if (M == 1L) 2 * k_geom[2] else 0)
    # kNN tables (from, to, weight, phi, distance) and sparseMatrix
    # construction copies; freed before the passes start
    build <- 48 * n_cells * (k_geom[1] + if (M == 1L) k_geom[2] else 0)
    out <- 8 * n_cells * (ell + npcs) * 2
    list(F = F, ell = ell, x = x, nbr = nbr, build = build, out = out,
         per_cell = 5 * 8 * F,
         # each forked worker's own R overhead (one chunk's garbage before
         # the young-generation collection, and touched pages of the
         # inherited heap)
         worker = 1e9,
         # the covariance accumulator, updated in place: one F x F matrix
         gram = if (method == "gram") 8 * F^2 else 0,
         base = 1.5e9)
}

# Warn when the estimated peak of this run exceeds the machine's RAM
.agfCheckMemory <- function(X, n_cells, n_genes, npcs, ctrl, chunk_size,
                            knn0, knn1) {
    ram <- .availableRamGb()
    if (is.na(ram)) return(invisible(NULL))
    on_disk <- !(is.matrix(X) || inherits(X, 'dgCMatrix'))
    density <- if (inherits(X, 'dgCMatrix'))
        length(X@x) / (as.double(n_genes) * n_cells) else 1
    k <- c(nrow(knn0), if (!is.null(knn1)) nrow(knn1)) / n_cells
    m <- .agfMemoryModel(n_cells, n_genes, density, k, npcs,
                         ctrl$oversample, on_disk, ctrl$method,
                         M = if (is.null(knn1)) 0L else 1L)
    # X is already in memory and counted by R; count only what the run adds
    peak <- m$base + m$nbr + m$out +
        ctrl$num_cores * (m$worker + m$per_cell * chunk_size + m$gram)
    if (peak > 0.9 * ram * 1e9)
        warning(sprintf(paste0(
            'estimated peak %.0f GB is close to or above RAM (%.0f GB): ',
            'lower agf_control$chunk_size or num_cores; see planBanksyAGF()'),
            peak / 1e9, ram))
    invisible(peak)
}

# Physical RAM in GB, or NA when it cannot be determined
.availableRamGb <- function() {
    gb <- NA_real_
    if (file.exists('/proc/meminfo')) {
        mi <- readLines('/proc/meminfo', n = 3L)
        line <- grep('^MemTotal', mi, value = TRUE)
        if (length(line)) gb <- as.numeric(gsub('\\D', '', line)) / 1024^2
    } else if (Sys.info()[["sysname"]] == "Darwin") {
        b <- suppressWarnings(tryCatch(
            as.numeric(system('sysctl -n hw.memsize', intern = TRUE)),
            error = function(e) NA_real_))
        gb <- b / 1024^3
    }
    gb
}

#' Plan memory and cores for lazy PCA with the AGF.
#'
#' @details
#' Estimates the memory of \code{runBanksyPCA(lazy = TRUE, use_agf = TRUE)}
#' and recommends \code{chunk_size} and \code{num_cores} for a machine.
#'
#' Memory has three parts. Fixed: the expression matrix (unless on disk, e.g.
#' BPCells), three sparse neighbour matrices, about 1.5 GB of R overhead, and
#' the output. Per worker: about 1 GB of R overhead plus five dense buffers of
#' \code{3 * n_genes x chunk_size} doubles (plus a \code{3 * n_genes} square
#' matrix for \code{method = "gram"}). Workers share the fixed part, so
#' memory grows with \code{num_cores} only through the per-worker part.
#'
#' The recommendation keeps a headroom of 15\% of RAM (at least 4 GB) unused,
#' uses as many of the cores as fit, and then the largest chunk (at most
#' 20,000 cells) that still fits. Sparse products are limited by memory
#' bandwidth, so speed-up from extra cores is sublinear; measure before
#' assuming more cores help.
#'
#' @param n_cells Number of cells.
#' @param n_genes Number of genes (features of the expression assay).
#' @param ram_gb RAM of the machine in GB. Detected when NULL (Linux, macOS).
#' @param cores Cores you are willing to use. Defaults to all but one.
#' @param density Fraction of nonzero entries in the expression matrix.
#' @param k_geom Neighbours for the mean neighbourhood and the AGF.
#' @param npcs Number of PCs.
#' @param oversample Extra subspace dimensions (\code{agf_control}).
#' @param x_on_disk Whether the expression matrix is on disk (e.g. BPCells).
#' @param method "rsvd" or "gram".
#' @param headroom Fraction of RAM to leave free.
#' @param verbose Print a summary.
#' @param M 1 (default) for the AGF, 0 for the chunked path without it
#'   (\code{2 * n_genes} features, one neighbour matrix).
#'
#' @return Invisibly, a list with the recommended \code{chunk_size} and
#'   \code{num_cores} and the memory breakdown in GB.
#'
#' @export
#'
#' @examples
#' planBanksyAGF(n_cells = 1e7, n_genes = 2000, ram_gb = 128, cores = 16)
planBanksyAGF <- function(n_cells, n_genes, ram_gb = NULL, cores = NULL,
                          density = 0.1, k_geom = c(15, 30), npcs = 50,
                          oversample = 10, x_on_disk = FALSE,
                          method = c("rsvd", "gram"), headroom = 0.15,
                          verbose = TRUE, M = 1L) {
    method <- match.arg(method)
    stopifnot(M %in% c(0, 1))
    if (is.null(ram_gb)) ram_gb <- .availableRamGb()
    if (is.na(ram_gb)) stop('could not detect RAM; supply ram_gb')
    if (is.null(cores))
        cores <- max(1L, parallel::detectCores(logical = FALSE) - 1L)
    m <- .agfMemoryModel(n_cells, n_genes, density, k_geom, npcs,
                         oversample, x_on_disk, method, M = M)
    if (!x_on_disk && density * n_genes * n_cells > .Machine$integer.max)
        warning('about ', signif(density * n_genes * n_cells, 2),
                ' nonzeros: over the 2^31 - 1 limit of an in-memory ',
                'dgCMatrix. Keep the expression matrix on disk (BPCells) and ',
                'set x_on_disk = TRUE')
    gb <- 1e9
    reserve <- max(headroom * ram_gb, 4) * gb
    fixed <- m$base + m$x + m$nbr + m$out
    budget <- ram_gb * gb - reserve - fixed
    # Construction peak (before the passes) must also fit
    if (ram_gb * gb - reserve < m$base + m$x + m$nbr + m$build)
        warning('building the neighbour matrices alone may not fit')
    if (budget <= 0) {
        if (verbose) message('Fixed memory (', round(fixed / gb, 1),
                             ' GB) exceeds the budget; this will not fit.')
        return(invisible(list(chunk_size = NA, num_cores = 0L)))
    }
    pick <- NULL
    for (c in c(20000, 10000, 5000, 2000, 1000, 500)) {
        per_worker <- m$worker + m$per_cell * min(c, n_cells) + m$gram
        w <- min(cores, floor(budget / per_worker))
        if (is.null(pick) || w > pick$w) pick <- list(c = min(c, n_cells),
                                                     w = w, pw = per_worker)
        if (w >= cores) break
    }
    if (pick$w < 1L) {
        if (verbose) message('Even one worker with 500-cell chunks does not ',
                             'fit; reduce n_genes or use method = "rsvd".')
        return(invisible(list(chunk_size = NA, num_cores = 0L)))
    }
    peak <- fixed + pick$w * pick$pw
    res <- list(chunk_size = as.integer(pick$c), num_cores = as.integer(pick$w),
                per_worker_gb = pick$pw / gb, fixed_gb = fixed / gb,
                peak_gb = peak / gb, ram_gb = ram_gb,
                headroom_gb = (ram_gb * gb - peak) / gb,
                breakdown_gb = c(expression = m$x, neighbours = m$nbr,
                                 output = m$out, r_base = m$base) / gb)
    if (verbose) {
        message(sprintf(paste0(
            'Fixed memory %.1f GB (expression %.1f, neighbour matrices %.1f, ',
            'output %.1f, R %.1f).\n',
            'Each worker needs %.1f GB with chunk_size = %d.\n',
            'With %.0f GB RAM and %d cores: use num_cores = %d, ',
            'chunk_size = %d. Peak about %.0f GB, leaving %.0f GB free.'),
            res$fixed_gb, res$breakdown_gb[["expression"]],
            res$breakdown_gb[["neighbours"]], res$breakdown_gb[["output"]],
            res$breakdown_gb[["r_base"]], res$per_worker_gb, res$chunk_size,
            ram_gb, as.integer(cores), res$num_cores, res$chunk_size,
            res$peak_gb, res$headroom_gb))
        if (res$num_cores < cores)
            message('Memory, not cores, is the limit: more workers would ',
                    'need smaller chunks than 500 cells or more RAM.')
    }
    invisible(res)
}
