# Exact-copy check for tiled data (PLAN.md, Phase 3a). On tiles made with
# make_tiles.R noise=none layout=separate, every copy's rows of the PCA
# embedding must equal the original's, up to one constant factor:
#   - the gaps keep every cell's neighbours inside its own copy, so each
#     column of the big BANKSY matrix is a copy of a column of the original;
#   - z-scoring per copy gives identical statistics; z-scoring globally gives
#     identical means and SDs off by one factor common to every row;
#   - so the covariance is a constant times the original's: same PCs.
# The reference is computed on copy 1 alone, which is small. With group=TRUE
# it uses copies 1 and 2 instead, so that it also has several groups: then
# the randomized SVD takes the same start pass as the big run (with a single
# group the start is folded into the statistics pass, from a different
# effective start block), and rsvd must match exactly too.
#
#   Rscript dev/agf-chunked/R/check_copies.R data=rds:/data/tiles20.rds \
#       method=rsvd n_iter=4 group=TRUE num_cores=8 chunk_size=10000 \
#       emb=/data/tiles20_emb.rds out=dev/agf-chunked/results/copies.csv
#
# emb= reuses an embedding saved by bench_scale.R save_emb=..., which must
# have been run with the same M, method, n_iter, oversample, npcs, lambda,
# k_geom and group; otherwise the big run is done here. Appends one row per
# checked copy (at most max_copies, evenly spread, always the first and last)
# and prints the worst. Pass: sin_all <= 1e-6 and jaccard >= 0.999 for every
# copy (not exactly 1: rounding can swap two near-equal k-th distances).

source("dev/agf-chunked/R/common.R")
source("dev/agf-chunked/R/load_data.R")

a <- parse_args(list(
    data = "", lambda = 0.2, k_geom = c(15, 30), npcs = 20, method = "rsvd",
    n_iter = 4, oversample = 10, chunk_size = 0, num_cores = 1,
    group = FALSE, emb = "", max_copies = 20, knn_k = 20, tag = "", M = 1,
    ref_cores = 8,
    out = "dev/agf-chunked/results/copies.csv"))
stopifnot("give data=" = nzchar(a$data))

se <- load_dataset(a$data)
tiles <- metadata(se)$tiles
stopifnot("not made by make_tiles.R" = !is.null(tiles),
          all(c("tile", "source", "orig") %in% colnames(colData(se))))
if (tiles$noise != "none")
    warning("copies have noise=", tiles$noise, ": they are not identical, ",
            "so expect approximate agreement only")
if (tiles$layout != "separate")
    warning("layout=", tiles$layout, ": cells near seams gain neighbours ",
            "from the next copy, so expect approximate agreement only")
group <- if (a$group) "sample" else NULL
key <- paste(se$source, se$orig)

agf <- function(x, num_cores, chunk_size)
    run_agf(x, a$lambda, a$npcs, a$k_geom, "data", group = group,
            num_cores = num_cores, M = a$M, method = a$method,
            n_iter = a$n_iter,
            oversample = a$oversample,
            chunk_size = if (chunk_size > 0) chunk_size else NULL)

# --- big run -------------------------------------------------------------------
if (nzchar(a$emb)) {
    big <- readRDS(a$emb)
    stopifnot(nrow(big) == ncol(se), ncol(big) >= a$npcs)
    big <- big[, seq_len(a$npcs), drop = FALSE]
    t_big <- NA
    log_msg("big embedding read from ", a$emb)
} else {
    log_msg("big run: ", ncol(se), " cells")
    r <- agf(se, a$num_cores, a$chunk_size)
    big <- r$emb
    t_big <- r$time
}

# --- reference on copy 1 (copies 1-2 with groups) ------------------------------
ref_tiles <- if (a$group) 1:2 else 1L
if (a$group && tiles$copies < 2) stop("group=TRUE needs at least 2 copies")
ref_cells <- which(se$tile %in% ref_tiles)
sub <- se[, ref_cells]
assay(sub, "data") <- as(assay(sub, "data"), "dgCMatrix")
log_msg("reference: ", length(ref_cells), " cells (copies ",
        paste(ref_tiles, collapse = ", "), ")")
# Workers do not change the result (tested to 1e-8); they only make the
# reference, which is n_ref cells from scratch, faster
ref <- agf(sub, as.integer(min(a$ref_cores, parallel::detectCores())), 0)
in_first <- which(sub$tile == 1L)
ref_emb <- ref$emb[in_first, , drop = FALSE]
ref_key <- key[ref_cells][in_first]
ref_knn <- knn_index(ref_emb, a$knn_k)

# --- compare every checked copy against the reference --------------------------
all_tiles <- sort(unique(se$tile))
pick <- unique(all_tiles[round(seq(1, length(all_tiles),
                                   length.out = min(a$max_copies,
                                                    length(all_tiles))))])
# Each copy's comparison includes an exact 20-NN search in PC space, close to
# brute force in 20 dimensions (~47 s per 160k cells): run copies in parallel
rows <- parallel::mclapply(pick, mc.cores = as.integer(
        min(a$ref_cores, length(pick), parallel::detectCores())),
    FUN = function(t) {
    i <- which(se$tile == t)
    i <- i[match(ref_key, key[i])]
    if (anyNA(i)) stop("copy ", t, " is missing cells of the reference")
    e <- big[i, , drop = FALSE]
    data.frame(
        tag = a$tag, data = a$data, layout = tiles$layout,
        noise = tiles$noise, n_cells = ncol(se), copies = tiles$copies,
        M = a$M, method = a$method, n_iter = a$n_iter, group = a$group,
        num_cores = a$num_cores, chunk_size = a$chunk_size, copy = t,
        sin_all = sin_theta(ref_emb, e, a$npcs),
        sin5 = sin_theta(ref_emb, e, min(5L, a$npcs)),
        min_abs_cor5 = min(abs(diag(stats::cor(
            ref_emb[, 1:min(5L, a$npcs)], e[, 1:min(5L, a$npcs)])))),
        jaccard = knn_jaccard(ref_knn, knn_index(e, a$knn_k)),
        t_big = t_big)
})
bad <- vapply(rows, function(r) !is.data.frame(r), logical(1))
if (any(bad)) stop("comparison failed for copies ", toString(pick[bad]), ": ",
                   toString(unique(vapply(rows[bad], as.character, ""))))
res <- do.call(rbind, rows)
for (k in seq_len(nrow(res))) append_csv(res[k, ], a$out)

log_msg(sprintf(paste("%d copies checked: worst sin_all %.2e, worst sin5",
                      "%.2e, worst min|cor| %.8f, worst jaccard %.6f"),
                nrow(res), max(res$sin_all), max(res$sin5),
                min(res$min_abs_cor5), min(res$jaccard)))
ok <- max(res$sin_all) <= 1e-6 && min(res$jaccard) >= 0.999
log_msg(if (ok) "PASS" else "FAIL (expected only for noise != none or abutting)")
