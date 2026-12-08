# Benchmark Joseph Lee's lazy PCA (prabhakarlab/Banksy@feat-scaling, M = 0)
# on our tiles, for comparison with our chunked path. Run it against his
# package, installed in a separate library:
#
#   R_LIBS=~/Rlib_joseph Rscript dev/agf-chunked/R/bench_joseph.R \
#       data=rds:~/tiles/abca4_x7.rds backend=gram group=TRUE \
#       save_emb=... out=dev/agf-chunked/results/joseph_bench.csv
#
# backend: "cpp" (Lanczos on the sparse operator) or "gram".
# group=TRUE: per-sample (per-copy) kNN and scaling; FALSE: one tissue.
# tiles=N > 0: spatial_tiles = N (requires group=FALSE).
# workers: Gram workers (his default needs disk-backed input and output_dir;
# we keep scores in memory, so 1 unless set).

source("dev/agf-chunked/R/common.R")
source("dev/agf-chunked/R/load_data.R")
a <- parse_args(list(data = "", backend = "cpp", group = TRUE, tiles = 0,
                     lambda = 0.2, k_geom = 15, npcs = 20, num_cores = 1,
                     workers = 1, tag = "", save_emb = "",
                     out = "dev/agf-chunked/results/joseph_bench.csv"))
stopifnot(exists(".gram_spatial_source", envir = asNamespace("Banksy")))

t_load <- proc.time()[["elapsed"]]
se <- load_dataset(a$data)
t_load <- proc.time()[["elapsed"]] - t_load
log_msg(ncol(se), " cells, ", nrow(se), " genes, assay ",
        class(assay(se, "data"))[1], "; backend ", a$backend,
        ", group ", a$group, ", tiles ", a$tiles)

args <- list(se, assay_name = "data", use_agf = FALSE, lambda = a$lambda,
             npcs = as.integer(a$npcs), k_geom = as.integer(a$k_geom),
             lazy = TRUE, pca_backend = a$backend,
             group = if (isTRUE(a$group)) "sample" else NULL,
             num_cores = as.integer(a$num_cores), verbose = TRUE)
if (a$tiles > 0) args$spatial_tiles <- as.integer(a$tiles)
if (a$backend == "gram") args$workers <- as.integer(a$workers)
t0 <- proc.time()[["elapsed"]]
out <- do.call(runBanksyPCA, args)
t_pca <- proc.time()[["elapsed"]] - t0

nm <- grep("^PCA_M0", reducedDimNames(out), value = TRUE)[1]
emb <- reducedDim(out, nm)
if (nzchar(a$save_emb)) saveRDS(emb, a$save_emb)
append_csv(data.frame(
    tag = a$tag, data = a$data, n_cells = ncol(se), n_genes = nrow(se),
    assay_class = class(assay(se, "data"))[1], backend = a$backend,
    group = a$group, tiles = a$tiles, num_cores = a$num_cores,
    workers = a$workers, t_load = t_load, t_total = t_pca,
    peak_rss_master_mb = peak_rss_mb(),
    host = Sys.info()[["nodename"]]), a$out)
log_msg(sprintf("total %.1fs, master peak %.0f MB", t_pca, peak_rss_mb()))
