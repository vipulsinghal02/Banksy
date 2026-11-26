# Convert a public dataset into the SpatialExperiment RDS that
# load_dataset("rds:/path.rds") reads:
#   assay "data"    log-normalised expression of the n_hvg most variable genes
#   assay "counts"  raw counts of the same genes (make_tiles.R noise=poisson)
#   colData sample  section / sample of origin;  truth  when truth_col is set
#   spatialCoords   x, y with samples placed side by side (stagger_units)
#
# NOT YET RUN ON REAL FILES: written on the laptop without the data. On first
# use, check the messages about matrix orientation and the column names.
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

read_anndata <- function(path, meta) {
    m <- BPCells::open_matrix_anndata_hdf5(path)
    ids <- as.character(meta[[a$id_col]])
    # BPCells should return genes x cells; check rather than trust it
    if (!any(colnames(m) %in% ids) && any(rownames(m) %in% ids)) {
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
    list(counts = as(m[, keep], "dgCMatrix"),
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
