# Convert a public dataset into the SpatialExperiment RDS that
# load_dataset("rds:/path.rds") reads:
#   assay "data"    log-normalised expression of the n_hvg most variable genes
#   assay "counts"  raw counts of the same genes (make_tiles.R noise=poisson)
#   colData sample  section / sample of origin;  truth  when truth_col is set
#   spatialCoords   x, y with samples placed side by side (stagger_units)
#
# First run on real files 2026-11-27 (EC2): Allen Zhuang-ABCA-4 (AnnData, dense
# X, read through rhdf5; 53 s) and 10x Xenium Prime mouse brain (39 s). On new
# data, still check the messages about matrix orientation and the column names.
# Extra packages: rhdf5 (fast path for a dense h5ad X), R.utils (fread of
# cells.csv.gz), arrow (only for cells.parquet).
#
# 10x Xenium output bundles, one directory per section:
#   Rscript dev/agf-chunked/R/prep_external.R kind=xenium \
#       paths=/data/xen/sec1,/data/xen/sec2 n_hvg=5000 out=/data/xenium.rds
# Each directory needs cell_feature_matrix.h5 and cells.csv.gz (or
# cells.parquet, which needs the arrow package) with columns cell_id,
# x_centroid, y_centroid. Only "Gene Expression" features are kept, which
# drops the negative-control probes and codewords.
#
# An AnnData h5ad of raw counts plus a cell metadata CSV, e.g. the Allen Brain
# Cell Atlas MERFISH (use the "-raw.h5ad" file, not "-log2.h5ad"):
#   Rscript dev/agf-chunked/R/prep_external.R kind=anndata \
#       paths=/data/abca/C57BL6J-638850-raw.h5ad \
#       meta=/data/abca/cell_metadata.csv id_col=cell_label x_col=x y_col=y \
#       sample_col=brain_section_label n_hvg=2000 out=/data/abca.rds
# Several h5ad files (e.g. Zhuang-ABCA-1..4) must share their genes.
# sections=A,B keeps only those samples; truth_col=subclass adds labels.
#
# backend=bpcells also writes the two assays as BPCells matrix directories
# next to `out` (<out>_data, <out>_counts), so the RDS stays small. The
# normalisation itself runs on an in-memory dgCMatrix, so the counts must
# have fewer than 2^31 nonzeros (true for these panels up to ~10M cells).

source("dev/agf-chunked/R/common.R")
source("dev/agf-chunked/R/load_data.R")

a <- parse_args(list(
    kind = "xenium", paths = "", meta = "", id_col = "cell_label",
    x_col = "x", y_col = "y", sample_col = "brain_section_label",
    truth_col = "", sections = "", n_hvg = 2000, layout = "separate",
    backend = "dgc", out = ""))
stopifnot("give paths=" = any(nzchar(a$paths)),
          "give out=" = nzchar(a$out),
          a$kind %in% c("xenium", "anndata"),
          a$backend %in% c("dgc", "bpcells"),
          requireNamespace("BPCells", quietly = TRUE))

read_cells_table <- function(dir) {
    csv <- file.path(dir, "cells.csv.gz")
    pq <- file.path(dir, "cells.parquet")
    if (file.exists(csv)) return(as.data.frame(data.table::fread(csv)))
    if (file.exists(pq)) return(as.data.frame(arrow::read_parquet(pq)))
    stop("no cells.csv.gz or cells.parquet in ", dir)
}

read_xenium <- function(dir) {
    m <- BPCells::open_matrix_10x_hdf5(
        file.path(dir, "cell_feature_matrix.h5"),
        feature_type = "Gene Expression")
    cells <- read_cells_table(dir)
    j <- match(colnames(m), as.character(cells$cell_id))
    if (anyNA(j)) stop(sum(is.na(j)), " matrix barcodes of ", dir,
                       " are missing from the cells table")
    s <- basename(normalizePath(dir))
    counts <- as(m, "dgCMatrix")
    colnames(counts) <- paste0(s, "_", colnames(counts))
    list(counts = counts,
         xy = as.matrix(cells[j, c("x_centroid", "y_centroid")]),
         sample = rep(s, ncol(counts)), truth = NULL)
}

# Some h5ad files store X as a dense, chunked, compressed HDF5 dataset rather
# than a sparse group (the Allen ABCA MERFISH "-raw.h5ad" files do: chunks of
# 1,682 cells x 18 genes, gzip). BPCells reads such an X one cell at a time,
# and one cell's row spans many chunks, more than HDF5's default 1 MB chunk
# cache holds, so every chunk is decompressed again for each of its cells:
# ~25 s per 2,000 cells on Zhuang-ABCA-4 (~35 min for the file). Reading
# blocks of whole cells with rhdf5 takes 1.7 s for the same file. rhdf5 sees
# the dataset as genes x cells (R reverses HDF5's dimension order), in the
# same order as BPCells' dimnames (checked on Zhuang-ABCA-4).
h5ad_x_is_dense <- function(path) {
    if (!requireNamespace("rhdf5", quietly = TRUE)) {
        warning("rhdf5 not installed: reading a dense h5ad X through ",
                "BPCells, which can be very slow")
        return(FALSE)
    }
    ls <- rhdf5::h5ls(path, recursive = FALSE)
    identical(ls$otype[ls$name == "X"], "H5I_DATASET")
}

# Columns `j` of the dense X (genes x cells) as a dgCMatrix, read in blocks
# of `block` cells so that only one dense block is in memory at a time.
read_h5ad_dense <- function(path, j, dn, block = 50000L) {
    o <- order(j)
    js <- j[o]
    starts <- seq(1L, length(js), by = block)
    parts <- lapply(starts, function(s) {
        jj <- js[s:min(s + block - 1L, length(js))]
        d <- rhdf5::h5read(path, "X", index = list(NULL, jj))
        as(Matrix::Matrix(d, sparse = TRUE), "dgCMatrix")
    })
    rhdf5::h5closeAll()
    x <- do.call(cbind, parts)[, order(o), drop = FALSE]
    dimnames(x) <- list(dn[[1]], dn[[2]][j])
    message(path, ": read dense X with rhdf5 (", length(starts), " block(s))")
    x
}

read_anndata <- function(path, meta) {
    m <- BPCells::open_matrix_anndata_hdf5(path)
    ids <- as.character(meta[[a$id_col]])
    # BPCells should return genes x cells; check rather than trust it
    transposed <- !any(colnames(m) %in% ids) && any(rownames(m) %in% ids)
    if (transposed) {
        message(path, ": cells are rows, transposing")
        m <- t(m)
    }
    keep <- colnames(m)[colnames(m) %in% ids]
    if (length(keep) == 0L) stop("no cell of ", path, " is in the metadata (",
                                 a$id_col, ")")
    i <- match(keep, ids)
    if (any(nzchar(a$sections))) {
        ok <- as.character(meta[[a$sample_col]][i]) %in% a$sections
        keep <- keep[ok]
        i <- i[ok]
    }
    message(path, ": ", length(keep), " cells with metadata")
    counts <- if (!transposed && h5ad_x_is_dense(path))
        read_h5ad_dense(path, match(keep, colnames(m)), dimnames(m))
    else as(m[, keep], "dgCMatrix")
    list(counts = counts,
         xy = as.matrix(meta[i, c(a$x_col, a$y_col)]),
         sample = as.character(meta[[a$sample_col]][i]),
         truth = if (nzchar(a$truth_col)) as.character(meta[[a$truth_col]][i]))
}

if (a$kind == "xenium") {
    parts <- lapply(a$paths, read_xenium)
} else {
    stopifnot("give meta=" = nzchar(a$meta))
    meta <- as.data.frame(data.table::fread(a$meta))
    parts <- lapply(a$paths, read_anndata, meta = meta)
}
genes <- rownames(parts[[1]]$counts)
for (p in parts) if (!identical(rownames(p$counts), genes))
    stop("the inputs do not share the same genes in the same order")

counts <- do.call(cbind, lapply(parts, `[[`, "counts"))
xy <- do.call(rbind, lapply(parts, `[[`, "xy"))
sample <- unlist(lapply(parts, `[[`, "sample"))
truth <- if (a$kind == "anndata" && nzchar(a$truth_col))
    unlist(lapply(parts, `[[`, "truth"))
rm(parts)
log_msg(ncol(counts), " cells x ", nrow(counts), " genes, ",
        length(unique(sample)), " sample(s), ", length(counts@x),
        " nonzeros")

nh <- normalise_hvg(counts, a$n_hvg)
rm(counts)
xy <- stagger_units(xy[nh$keep_cells, , drop = FALSE],
                    sample[nh$keep_cells], a$layout)
attr(xy, "stagger") <- NULL
dimnames(xy) <- list(colnames(nh$x), c("x", "y"))
cd <- S4Vectors::DataFrame(sample = sample[nh$keep_cells],
                           row.names = colnames(nh$x))
if (!is.null(truth)) cd$truth <- truth[nh$keep_cells]

data <- nh$x
cnt <- nh$counts
if (a$backend == "bpcells") {
    base <- sub("\\.rds$", "", a$out)
    data <- BPCells::write_matrix_dir(data, paste0(base, "_data"),
                                      overwrite = TRUE)
    cnt <- BPCells::write_matrix_dir(cnt, paste0(base, "_counts"),
                                     overwrite = TRUE)
}
spe <- SpatialExperiment(assays = list(data = data, counts = cnt),
                         spatialCoords = xy, colData = cd)
saveRDS(spe, a$out)
log_msg("wrote ", ncol(spe), " cells x ", nrow(spe), " genes to ", a$out)
