# Build a large synthetic dataset by tiling copies of a real one in space.
# Two layouts, one for each shape of large data (PLAN.md, Phase 3a):
#   layout=separate  copies in a grid with wide gaps, each copy its own
#                    sample. Run with group = "sample": many datasets joined.
#   layout=abutting  copies one cell spacing apart, all one sample. Run with
#                    group = NULL: one large tissue, neighbours cross seams.
# Two kinds of copy:
#   noise=none     exact copies of the source's "data" assay. With
#                  layout=separate every copy's PCA embedding must equal the
#                  original's; check_copies.R tests this at any size.
#   noise=poisson  every count redrawn as Poisson(count), then normalised with
#                  the same genes: realistic replicates, not identical.
# A multi-sample source (data=dlpfc:151673+151674) tiles each of its samples
# `copies` times.
#
# jitter: before copying, every source cell is moved once by a uniform random
# amount of up to jitter x the median cell spacing (default 0.001), the same
# move in every copy. This removes exact distance ties: on a Visium grid many
# spots have their k-th and (k+1)-th neighbours at exactly equal distances,
# and the kNN search breaks such ties differently when more cells are present,
# so identical copies would otherwise get slightly different neighbours (about
# 26 of 54,585 neighbour pairs at k = 15 on DLPFC 151673). jitter=0 turns it
# off.
#
# Do NOT use tiled data to compare accuracy between methods or against truth:
# the copies share one covariance (the PCs are the original ones), and
# near-duplicate cells become each other's nearest neighbours in PC space.
# Use it for time, memory and the exact-copy check.
#
#   Rscript dev/agf-chunked/R/make_tiles.R data=rds:/data/xenium.rds \
#       copies=20 layout=separate noise=none out=/data/tiles20 backend=bpcells
#
# backend=bpcells writes a BPCells matrix directory `out` (no 2^31 nonzero
# limit; needs the BPCells package) plus <out>.rds, a SpatialExperiment whose
# "data" assay points at it. backend=dgc writes a single in-memory dgCMatrix
# into <out>.rds.
#
# colData of the result:
#   sample  the group label: "<source>_t<copy>" (separate) or "all" (abutting)
#   source  the source sample;  tile  the copy number (1..copies)
#   orig    the cell's column within its source sample;  truth  if present
# metadata(.)$tiles records the settings and the grid.

source("dev/agf-chunked/R/common.R")
source("dev/agf-chunked/R/load_data.R")

a <- parse_args(list(data = "dlpfc:151673", n_hvg = 2000, copies = 4,
                     layout = "separate", noise = "poisson", jitter = 1e-3,
                     out = "dev/agf-chunked/results/tiles", seed = 1,
                     backend = "dgc"))
stopifnot(a$layout %in% c("separate", "abutting"),
          a$noise %in% c("none", "poisson"),
          a$backend %in% c("dgc", "bpcells"))
if (a$backend == "bpcells") stopifnot(requireNamespace("BPCells",
                                                       quietly = TRUE))

se <- load_dataset(a$data, a$n_hvg)
cd <- colData(se)
src <- if ("sample" %in% colnames(cd)) as.character(cd$sample) else
    rep("s1", ncol(se))
sources <- unique(src)
cells <- split(seq_len(ncol(se)), factor(src, levels = sources))
cn <- colnames(se)
if (is.null(cn)) cn <- paste0("cell", seq_len(ncol(se)))
truth <- if ("truth" %in% colnames(cd)) as.character(cd$truth) else NULL
xy <- spatialCoords(se)[, 1:2]
set.seed(a$seed)
if (a$jitter > 0) {
    nn <- dbscan::kNN(xy[cells[[1]], , drop = FALSE], k = 1)$dist[, 1]
    amp <- a$jitter * stats::median(nn[nn > 0])
    xy <- xy + matrix(stats::runif(length(xy), -amp, amp), nrow(xy))
}

if (a$noise == "none") {
    x_src <- assay(se, "data")
    if (a$backend == "dgc") x_src <- as(x_src, "dgCMatrix")
    nnz_src <- if (inherits(x_src, "dgCMatrix")) length(x_src@x) else NA
} else {
    stopifnot("noise=poisson needs a counts assay" =
                  "counts" %in% assayNames(se))
    cnt <- as(assay(se, "counts"), "dgCMatrix")
    nnz_src <- length(cnt@x)  # an upper bound: Poisson draws add zeros
}
if (a$backend == "dgc" && !is.na(nnz_src) &&
    a$copies * nnz_src > .Machine$integer.max)
    stop(a$copies, " copies x ", nnz_src, " nonzeros exceed the dgCMatrix ",
         "limit of 2^31 - 1; use backend=bpcells")
rm(se)

normalise <- function(m) {
    lib <- Matrix::colSums(m)
    lib[lib == 0] <- 1
    x <- as(m %*% Matrix::Diagonal(x = 1e4 / lib), "dgCMatrix")
    x@x <- log1p(x@x)
    dimnames(x) <- dimnames(m)
    x
}

# Copy t of source sample s. Copies are ordered copy-major (all sources of
# copy 1 first), so check_copies.R finds copy 1 at the front.
units <- expand.grid(s = sources, t = seq_len(a$copies),
                     stringsAsFactors = FALSE)
one_copy <- function(s, t) {
    j <- cells[[s]]
    if (a$noise == "none") {
        m <- x_src[, j, drop = FALSE]
    } else {
        m <- cnt[, j, drop = FALSE]
        m@x <- as.numeric(rpois(length(m@x), m@x))
        m <- normalise(Matrix::drop0(m))
    }
    colnames(m) <- paste0(cn[j], "_t", t)
    m
}

unit_cd <- function(s, t) {
    j <- cells[[s]]
    d <- data.frame(
        sample = if (a$layout == "separate") paste0(s, "_t", t) else "all",
        source = s, tile = t, orig = seq_along(j), stringsAsFactors = FALSE)
    if (!is.null(truth)) d$truth <- truth[j]
    d
}

if (a$backend == "bpcells") {
    dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
    parts <- vector("list", nrow(units))
    for (u in seq_len(nrow(units))) {
        parts[[u]] <- BPCells::write_matrix_dir(
            one_copy(units$s[u], units$t[u]),
            file.path(a$out, sprintf("part%05d", u)), overwrite = TRUE)
        if (u %% 10 == 0) log_msg(u, " / ", nrow(units), " copies")
    }
    mat <- do.call(cbind, parts)
    mat <- BPCells::write_matrix_dir(mat, file.path(a$out, "all"),
                                     overwrite = TRUE)
    unlink(file.path(a$out, sprintf("part%05d", seq_len(nrow(units)))),
           recursive = TRUE)
} else {
    mat <- do.call(cbind, lapply(seq_len(nrow(units)), function(u)
        as(one_copy(units$s[u], units$t[u]), "dgCMatrix")))
}

col_df <- do.call(rbind, lapply(seq_len(nrow(units)), function(u)
    unit_cd(units$s[u], units$t[u])))
xy_rep <- do.call(rbind, lapply(seq_len(nrow(units)), function(u)
    xy[cells[[units$s[u]]], , drop = FALSE]))
xy_all <- stagger_units(xy_rep, paste(col_df$source, col_df$tile),
                        a$layout)
grid <- attr(xy_all, "stagger")
attr(xy_all, "stagger") <- NULL
dimnames(xy_all) <- list(colnames(mat), c("x", "y"))

out_se <- SpatialExperiment(
    assays = list(data = mat), spatialCoords = xy_all,
    colData = S4Vectors::DataFrame(col_df, row.names = colnames(mat)))
metadata(out_se)$tiles <- list(
    source_data = a$data, n_hvg = a$n_hvg, copies = a$copies,
    sources = sources, layout = a$layout, noise = a$noise,
    jitter = a$jitter, seed = a$seed,
    grid = grid)
rds <- paste0(a$out, ".rds")
saveRDS(out_se, rds)
log_msg("wrote ", ncol(out_se), " cells x ", nrow(out_se), " genes (",
        a$copies, " copies of ", length(sources), " source sample(s), ",
        a$layout, ", noise=", a$noise, ") to ", rds)
