# Step 2 of the merge prototype (our package): the chunked gram with the AGF,
# where each chunk is one of Joseph's tiles, read as core + halo, and the
# neighbour weights are built inside the tile (no n x n weight matrix). Three
# passes over the tiles: statistics, G, scores. Compared with our standard
# chunked gram on the same data (one tissue, M = 1).
#   Rscript bench_merge.R data=rds:... plan=plan.rds ref=emb.rds out=...
source("dev/agf-chunked/R/common.R")
source("dev/agf-chunked/R/load_data.R")
suppressPackageStartupMessages(library(Banksy))
ns <- asNamespace("Banksy")
a <- parse_args(list(data = "", plan = "", ref = "", lambda = 0.2, npcs = 20,
                     k0 = 15, k1 = 30, nt = 4, tag = "", save_emb = "",
                     out = "dev/agf-chunked/results/merge_bench.csv"))
se <- load_dataset(a$data)
X <- as(assay(se, "data"), "dgCMatrix")
locs <- as.matrix(SpatialExperiment::spatialCoords(se))
plan <- readRDS(a$plan)
g <- nrow(X); n <- ncol(X); F <- 3L * g; nt <- as.integer(a$nt)
log_msg(n, " cells, ", g, " genes, F = ", F, ", ", length(plan$tiles), " tiles")

# One tile: its expression (core then halo) and weights built from the
# tile's own coordinates; only the core columns are used.
tile_blocks <- function(tl) {
    Xt <- X[, tl$read, drop = FALSE]
    lt <- locs[tl$read, , drop = FALSE]
    knn0 <- ns$computeNeighbors(lt, spatial_mode = "kNN_median", k_geom = a$k0)
    knn1 <- ns$computeNeighbors(lt, spatial_mode = "kNN_median", k_geom = a$k1)
    mats <- ns$.agfWeightMats(knn0, knn1, ncol(Xt), center = TRUE)
    ns$.agfBlocks(Xt, mats, seq_along(tl$core), 0L, nt)
}
timer <- function(expr) { t0 <- proc.time()[["elapsed"]]; force(expr)
                          proc.time()[["elapsed"]] - t0 }

# Pass 1: statistics (Chan merge across tiles)
st <- NULL
t1 <- timer(for (tl in plan$tiles) {
    b <- tile_blocks(tl)
    st <- ns$.agfStatsMerge(st, ns$.agfStatsBlocks(b, seq_along(tl$core), 0L, nt))
})
const <- st$max == st$min
inv_sd <- ifelse(const, 0, 1 / sqrt(st$m2 / (st$n - 1)))
prep <- list(mu = matrix(st$mean, ncol = 1L), inv_sd = matrix(inv_sd, ncol = 1L),
             cell_group = NULL, M = 1L, n_genes = g)
sc <- ns$.agfScaling(prep, a$lambda)

# Pass 2: G
G <- matrix(0, F, F)
t2 <- timer(for (tl in plan$tiles) {
    b <- tile_blocks(tl)
    ns$.agfChunkGram(G, b, seq_along(tl$core), sc, 0L, nt)
})
ns$.agfGramFinish(G, sc, st$n)
eg <- ns$.agfTopEigen(G, as.integer(a$npcs))
U <- eg$vectors
rm(G); invisible(gc())

# Pass 3: scores of the core cells
emb <- matrix(0, n, a$npcs)
t3 <- timer(for (tl in plan$tiles) {
    b <- tile_blocks(tl)
    Hs <- sc$d[, 1] * (b$H - sc$mu[, 1])
    emb[tl$core, ] <- crossprod(Hs, U)
})
if (nzchar(a$save_emb)) saveRDS(emb, a$save_emb)

res <- data.frame(tag = a$tag, data = a$data, n_cells = n, n_genes = g,
    tiles = length(plan$tiles), read_per_cell = sum(lengths(lapply(plan$tiles, `[[`, "read"))) / n,
    t_plan = plan$t_plan, t_stats = t1, t_gram = t2, t_scores = t3,
    t_total = plan$t_plan + t1 + t2 + t3, peak_rss_mb = peak_rss_mb())
if (nzchar(a$ref)) {
    ref <- readRDS(a$ref)
    for (k in c(5, 10, 15, 20)) res[[paste0("sin_", k)]] <- sin_theta(emb, ref, k)
    res$knn_overlap <- mean(knn_jaccard(knn_index(emb, 20), knn_index(ref, 20)))
}
append_csv(res, a$out)
print(res)
