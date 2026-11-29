# Convert whole-transcriptome spatial data into the RDS that load_data.R's
# rds: loader reads (a SpatialExperiment with a log-normalised "data" assay),
# keeping ALL detected genes (no HVG selection): these sets exist to test the
# methods at large F, where the covariance method's F x F matrix is costly.
#
#   Rscript dev/agf-chunked/R/prep_bigpanel.R kind=visiumhd \
#       in=~/data/visiumhd_mbrain/binned_outputs/square_008um \
#       out=~/data/visiumhd_mbrain/visiumhd_mbrain_008um.rds name=visiumhd_mbrain
#   Rscript dev/agf-chunked/R/prep_bigpanel.R kind=h5ad \
#       in=~/data/mosta/E16.5_E1S3.MOSTA.h5ad out=~/data/mosta/mosta_e165.rds name=mosta_e165
#
# kind=visiumhd: Space Ranger binned output folder (filtered_feature_bc_matrix.h5
#   and spatial/tissue_positions.parquet; needs the arrow package). Coordinates
#   are the bin grid (array_col, array_row), one unit per bin.
# kind=h5ad: AnnData. Counts from layers/count or layers/counts when present,
#   else X; coordinates from obsm/spatial, else obs x and y.
# Genes detected in fewer than min_cells cells are dropped. crop=N also writes
# <out>_cropN.rds: the N cells nearest the tissue centre (a compact window), for
# runs too slow or too large at full size.

source("dev/agf-chunked/R/common.R")
suppressPackageStartupMessages({
    library(Matrix); library(SpatialExperiment); library(rhdf5)
})
a <- parse_args(list(kind = "visiumhd", `in` = "", out = "", name = "s1",
                     min_cells = 10, crop = 20000))
inp <- path.expand(a[["in"]]); out <- path.expand(a$out)
h5_dense_or_csr <- function(f, grp) {
    # AnnData sparse (csr_matrix: cells x genes) or dense; returns genes x cells dgCMatrix
    info <- h5ls(f, recursive = TRUE)
    if (any(info$group == paste0("/", grp) & info$name == "indptr") ||
        any(info$group == grp & info$name == "indptr")) {
        x <- as.numeric(h5read(f, paste0(grp, "/data")))
        i <- as.integer(h5read(f, paste0(grp, "/indices")))
        p <- as.integer(h5read(f, paste0(grp, "/indptr")))
        enc <- h5readAttributes(f, grp)
        shp <- as.integer(enc$shape)
        if (identical(enc[["encoding-type"]], "csc_matrix"))
            return(t(sparseMatrix(i = i + 1L, p = p, x = x, dims = shp[c(1, 2)])))
        # csr cells x genes == csc genes x cells
        return(sparseMatrix(i = i + 1L, p = p, x = x, dims = rev(shp)))
    }
    m <- h5read(f, grp)          # rhdf5 returns it transposed: genes x cells
    as(m, "CsparseMatrix")
}

if (a$kind == "visiumhd") {
    f <- file.path(inp, "filtered_feature_bc_matrix.h5")
    x <- as.numeric(h5read(f, "matrix/data"))
    i <- as.integer(h5read(f, "matrix/indices"))
    p <- as.integer(h5read(f, "matrix/indptr"))
    shp <- as.integer(h5read(f, "matrix/shape"))
    cnt <- sparseMatrix(i = i + 1L, p = p, x = x, dims = shp)
    rownames(cnt) <- make.unique(as.character(h5read(f, "matrix/features/name")))
    colnames(cnt) <- as.character(h5read(f, "matrix/barcodes"))
    pos <- as.data.frame(arrow::read_parquet(
        file.path(inp, "spatial", "tissue_positions.parquet")))
    pos <- pos[match(colnames(cnt), pos$barcode), ]
    stopifnot(!anyNA(pos$barcode))
    xy <- cbind(x = as.numeric(pos$array_col), y = as.numeric(pos$array_row))
} else if (a$kind == "h5ad") {
    info <- h5ls(inp, recursive = TRUE)
    layers <- info$name[info$group == "/layers"]
    grp <- if ("count" %in% layers) "layers/count" else
           if ("counts" %in% layers) "layers/counts" else "X"
    message("counts from ", grp)
    cnt <- h5_dense_or_csr(inp, grp)
    var_idx <- h5readAttributes(inp, "var")[["_index"]]
    obs_idx <- h5readAttributes(inp, "obs")[["_index"]]
    genes <- as.character(h5read(inp, paste0("var/", if (is.null(var_idx)) "_index" else var_idx)))
    cells <- as.character(h5read(inp, paste0("obs/", if (is.null(obs_idx)) "_index" else obs_idx)))
    rownames(cnt) <- make.unique(genes); colnames(cnt) <- make.unique(cells)
    if (any(info$group == "/obsm" & info$name == "spatial")) {
        s <- h5read(inp, "obsm/spatial")
        s <- if (nrow(s) == ncol(cnt)) s else t(s)
        xy <- cbind(x = as.numeric(s[, 1]), y = as.numeric(s[, 2]))
    } else {
        xy <- cbind(x = as.numeric(h5read(inp, "obs/x")),
                    y = as.numeric(h5read(inp, "obs/y")))
    }
    if (any(abs(cnt@x - round(cnt@x)) > 1e-6))
        warning(grp, " does not look like integer counts")
} else stop("kind must be visiumhd or h5ad")

H5close()
keep_c <- Matrix::colSums(cnt) > 0
cnt <- cnt[, keep_c]; xy <- xy[keep_c, , drop = FALSE]
detected <- tabulate(cnt@i + 1L, nbins = nrow(cnt))
cnt <- cnt[detected >= a$min_cells, ]
lib <- Matrix::colSums(cnt)
dat <- as(cnt %*% Diagonal(x = 1e4 / lib), "CsparseMatrix")
dat@x <- log1p(dat@x)
dimnames(dat) <- dimnames(cnt)
rownames(xy) <- colnames(dat)
message(sprintf("%s: %d cells, %d genes (of %d), %.3g nonzeros (%.0f per cell)",
                a$name, ncol(dat), nrow(dat), length(detected), length(dat@x),
                length(dat@x) / ncol(dat)))
mk <- function(m, xy)
    SpatialExperiment(assays = list(data = m), spatialCoords = xy,
                      colData = S4Vectors::DataFrame(sample = rep(a$name, ncol(m)),
                                                     row.names = colnames(m)))
saveRDS(mk(dat, xy), out)
message("wrote ", out)
if (a$crop > 0 && a$crop < ncol(dat)) {
    ctr <- apply(xy, 2, stats::median)
    d2 <- (xy[, 1] - ctr[1])^2 + (xy[, 2] - ctr[2])^2
    j <- order(d2)[seq_len(a$crop)]
    co <- sub("\\.rds$", sprintf("_crop%dk.rds", a$crop %/% 1000), out)
    saveRDS(mk(dat[, j], xy[j, , drop = FALSE]), co)
    message("wrote ", co)
}
