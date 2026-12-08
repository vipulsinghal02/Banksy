# Step 2 of the merge prototype (our package): the chunked gram with the AGF,
# where each chunk is one of Joseph's tiles, read as core + halo, and the
# neighbour weights are built inside the tile (no n x n weight matrix). Three
# passes over the tiles: statistics, G, scores. The expression stays in its
# own backend (dgCMatrix in memory, or BPCells on disk) and only one tile is
# converted to a dgCMatrix at a time. Each tile's weights are built in pass 1
# and cached on disk for passes 2 and 3.
#   Rscript bench_merge.R data=rds:... plan=plan.rds [ref=emb.rds] \
#       [copies=TRUE] cache=dir nt=16 out=...
# ref: compare with another embedding of the same cells (sin theta, overlap).
# copies: the copy check (exact tiled copies, colData$sample = copy): each
# copy's rows must equal copy 1's.
source("dev/agf-chunked/R/common.R")
source("dev/agf-chunked/R/load_data.R")
suppressPackageStartupMessages(library(Banksy))
ns <- asNamespace("Banksy")
a <- parse_args(list(data = "", plan = "", ref = "", copies = FALSE, overlap = FALSE,
                     lambda = 0.2, npcs = 20, k0 = 15, k1 = 30, nt = 16,
                     cache = "", tag = "", save_emb = "",
                     out = "dev/agf-chunked/results/merge_bench.csv"))
t_load <- proc.time()[["elapsed"]]
se <- load_dataset(a$data)
X <- assay(se, "data")
locs <- as.matrix(SpatialExperiment::spatialCoords(se))
t_load <- proc.time()[["elapsed"]] - t_load
plan <- readRDS(a$plan)
g <- nrow(X); n <- ncol(X); F <- 3L * g; nt <- as.integer(a$nt)
ntile <- length(plan$tiles)
log_msg(n, " cells, ", g, " genes, F = ", F, ", ", ntile, " tiles, assay ",
        class(X)[1], ", load ", round(t_load, 1), "s")
cache <- if (nzchar(a$cache)) a$cache else file.path(Sys.getenv("HOME"), "tiles", paste0("merge_w_", Sys.getpid()))
dir.create(cache, showWarnings = FALSE, recursive = TRUE)
wpath <- function(i) file.path(cache, sprintf("w%05d.rds", i))
tm <- c(read = 0, knn = 0, build = 0, stats = 0, gram = 0, scores = 0)
tick <- function(key, expr) {
    t0 <- proc.time()[["elapsed"]]; v <- force(expr)
    tm[[key]] <<- tm[[key]] + proc.time()[["elapsed"]] - t0; v
}

tile_x <- function(tl) tick("read", as(X[, tl$read, drop = FALSE], "dgCMatrix"))
tile_w <- function(i, tl) {
    if (file.exists(wpath(i))) return(readRDS(wpath(i)))
    tick("knn", {
        lt <- locs[tl$read, , drop = FALSE]
        knn0 <- ns$computeNeighbors(lt, spatial_mode = "kNN_median", k_geom = a$k0)
        knn1 <- ns$computeNeighbors(lt, spatial_mode = "kNN_median", k_geom = a$k1)
        mats <- ns$.agfWeightMats(knn0, knn1, length(tl$read), center = TRUE)
        # only the core columns are ever used
        J <- seq_along(tl$core)
        mats <- lapply(mats, function(m) m[, J, drop = FALSE])
    })
    saveRDS(mats, wpath(i), compress = FALSE)
    mats
}
tile_blocks <- function(i) {
    tl <- plan$tiles[[i]]
    Xt <- tile_x(tl)
    mats <- tile_w(i, tl)
    tick("build", ns$.agfBlocks(Xt, mats, seq_along(tl$core), 0L, nt))
}

# Pass 0: every tile's weights, in parallel (forked, before any OpenMP or
# BLAS threads start in this process), cached on disk
t0w <- system.time(invisible(parallel::mclapply(seq_len(ntile), function(i) {
    tile_w(i, plan$tiles[[i]]); NULL }, mc.cores = nt, mc.preschedule = FALSE)))[["elapsed"]]
stopifnot(all(file.exists(wpath(seq_len(ntile)))))
log_msg(sprintf("pass 0 (tile weights, %d processes): %.1fs", nt, t0w))

# Pass 1: statistics (Chan merge across tiles)
st <- NULL
t1 <- system.time(for (i in seq_len(ntile)) {
    b <- tile_blocks(i)
    st <- tick("stats", ns$.agfStatsMerge(st,
        ns$.agfStatsBlocks(b, seq_along(plan$tiles[[i]]$core), 0L, nt)))
})[["elapsed"]]
log_msg(sprintf("pass 1 (statistics, weights): %.1fs", t1))
const <- st$max == st$min
inv_sd <- ifelse(const, 0, 1 / sqrt(st$m2 / (st$n - 1)))
prep <- list(mu = matrix(st$mean, ncol = 1L), inv_sd = matrix(inv_sd, ncol = 1L),
             cell_group = NULL, M = 1L, n_genes = g)
sc <- ns$.agfScaling(prep, a$lambda)
old_blas <- ns$agf_blas_threads(nt)

# Pass 2: G
G <- matrix(0, F, F)
t2 <- system.time(for (i in seq_len(ntile)) {
    b <- tile_blocks(i)
    tick("gram", ns$.agfChunkGram(G, b, seq_along(plan$tiles[[i]]$core), sc, 0L, nt))
})[["elapsed"]]
ns$.agfGramFinish(G, sc, st$n)
eg <- ns$.agfTopEigen(G, as.integer(a$npcs))
U <- eg$vectors
rm(G); invisible(gc())
log_msg(sprintf("pass 2 (G): %.1fs", t2))

# Pass 3: scores of the core cells
emb <- matrix(0, n, a$npcs)
t3 <- system.time(for (i in seq_len(ntile)) {
    b <- tile_blocks(i)
    emb[plan$tiles[[i]]$core, ] <- tick("scores",
        crossprod(sc$d[, 1] * (b$H - sc$mu[, 1]), U))
})[["elapsed"]]
log_msg(sprintf("pass 3 (scores): %.1fs", t3))
if (nzchar(a$save_emb)) saveRDS(emb, a$save_emb)
if (!nzchar(a$cache)) unlink(cache, recursive = TRUE)

res <- data.frame(tag = a$tag, data = a$data, n_cells = n, n_genes = g,
    assay_class = class(X)[1], tiles = ntile,
    read_per_cell = sum(lengths(lapply(plan$tiles, `[[`, "read"))) / n,
    nt = nt, t_load = t_load, t_plan = plan$t_plan, t_weights = t0w, t_pass1 = t1, t_pass2 = t2,
    t_pass3 = t3, t_total = plan$t_plan + t0w + t1 + t2 + t3,
    t_read = tm[["read"]], t_knn = tm[["knn"]], t_build = tm[["build"]],
    t_stats = tm[["stats"]], t_gram = tm[["gram"]], t_scores = tm[["scores"]],
    peak_rss_mb = peak_rss_mb(), host = Sys.info()[["nodename"]])
if (nzchar(a$ref)) {
    ref <- readRDS(a$ref)
    for (k in c(5, 10, 15, 20)) res[[paste0("sin_", k)]] <- sin_theta(emb, ref, k)
    # kNN overlap is an R loop over cells: slow above ~100k cells
    if (isTRUE(a$overlap))
        res$knn_overlap <- knn_jaccard(knn_index(emb, 20), knn_index(ref, 20))
}
if (isTRUE(a$copies)) {
    # make_tiles.R labels each copy in colData$tile and each cell's original
    # index in colData$orig
    cd <- colData(se)
    tl <- cd$tile; u <- sort(unique(tl))
    idx <- function(t) { w <- which(tl == t); w[order(cd$orig[w])] }
    one <- idx(u[1])
    res$copy_check_worst_sin20 <- max(vapply(u[-1], function(t)
        sin_theta(emb[one, ], emb[idx(t), ], a$npcs), numeric(1)))
    res$n_copies <- length(u)
}
append_csv(res, a$out)
print(t(res))
