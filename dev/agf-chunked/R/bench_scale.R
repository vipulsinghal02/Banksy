# One timed run of the chunked AGF PCA, for scaling and core-count tests.
# Run one configuration per process, under memwatch.sh so the memory of all
# forked workers is measured:
#
#   dev/agf-chunked/memwatch.sh dev/agf-chunked/results/mem.csv -- \
#     Rscript dev/agf-chunked/R/bench_scale.R data=rds:/data/tiles20.rds \
#       method=rsvd n_iter=4 chunk_size=10000 num_cores=8 \
#       out=dev/agf-chunked/results/bench.csv
#
# Appends one row to `out`: sizes, settings, the tile layout (if made by
# make_tiles.R), wall time of the neighbour search and per pass, total time,
# and the master process's peak RSS (memwatch.sh records the whole tree).
# group=TRUE runs with group = "sample" (use it for layout=separate tiles and
# real multi-sample data). save_emb=<path>.rds keeps the embedding for
# check_copies.R emb=<path>.rds.

source("dev/agf-chunked/R/common.R")
source("dev/agf-chunked/R/load_data.R")

a <- parse_args(list(
    data = "dlpfc:151673", n_hvg = 2000, lambda = 0.2, k_geom = c(15, 30),
    npcs = 20, method = "rsvd", n_iter = 4, oversample = 10, chunk_size = 0,
    num_cores = 1, group = FALSE, tag = "", save_emb = "", M = 1,
    sparse = "auto", num_threads = 1,
    out = "dev/agf-chunked/results/bench.csv"))
# sparse = auto (decide from density), TRUE (own and H0 sparse) or FALSE
sparse_opt <- switch(a$sparse, auto = NULL, `TRUE` = TRUE, `FALSE` = FALSE,
                     stop("sparse must be auto, TRUE or FALSE"))

t_load <- proc.time()[["elapsed"]]
se <- load_dataset(a$data, a$n_hvg)
t_load <- proc.time()[["elapsed"]] - t_load
log_msg(ncol(se), " cells, ", nrow(se), " genes, assay class ",
        class(assay(se, "data"))[1])
# The planner models the chunked path only; for M = 0 method = "lazy"
# (Joseph's sparse operator) there is no prediction
lazy_op <- a$M == 0 && a$method == "lazy"
plan <- if (lazy_op) list(peak_gb = NA, per_worker_gb = NA) else
    planBanksyAGF(ncol(se), nrow(se), cores = a$num_cores,
                  k_geom = a$k_geom, npcs = a$npcs,
                  oversample = a$oversample, method = a$method, M = a$M,
                  x_on_disk = !inherits(assay(se, "data"), "dgCMatrix"))

r <- run_agf(se, a$lambda, a$npcs, a$k_geom, "data",
             group = if (a$group) "sample" else NULL,
             num_cores = a$num_cores, method = a$method, M = a$M,
             n_iter = a$n_iter, oversample = a$oversample,
             chunk_size = if (a$chunk_size > 0) a$chunk_size else NULL,
             sparse = sparse_opt, num_threads = as.integer(a$num_threads))
# The sparse operator records no per-pass diagnostics: fill with NA
tm <- if (lazy_op) c(neighbors = NA, stats = NA) else r$diag$timings
nz <- function(x) if (is.null(x)) NA else x
# Chunk-build time per pass (main process only; NA with num_cores > 1)
bt <- if (lazy_op) NULL else r$diag$build_timings
fmt <- function(v) if (is.null(v)) NA_character_ else
    paste(sprintf("%s=%.2f", names(v), v), collapse = ";")
if (nzchar(a$save_emb)) saveRDS(r$emb, a$save_emb)
tiles <- metadata(se)$tiles
append_csv(data.frame(
    tag = a$tag, data = a$data, n_cells = ncol(se), n_genes = nrow(se),
    assay_class = class(assay(se, "data"))[1],
    layout = if (is.null(tiles)) NA else tiles$layout,
    copies = if (is.null(tiles)) NA else tiles$copies,
    group = a$group, n_groups = length(unique(se$sample)),
    M = a$M, method = a$method,
    n_iter = a$n_iter, oversample = a$oversample,
    chunk_size = nz(r$diag$chunk_size), n_chunks = nz(r$diag$n_chunks),
    sparse = a$sparse, sparse_rows = nz(r$diag$sparse_rows),
    num_cores = a$num_cores, num_threads = a$num_threads,
    passes = nz(r$diag$passes),
    t_load = t_load, t_total = r$time, t_neighbors = tm[["neighbors"]],
    t_stats = tm[["stats"]],
    t_pass_median = if (lazy_op) NA_real_ else
        unname(median(tm[!names(tm) %in% c("neighbors", "stats")])),
    captured = nz(r$diag$captured), peak_rss_master_mb = peak_rss_mb(),
    plan_peak_gb = plan$peak_gb, plan_per_worker_gb = plan$per_worker_gb,
    t_build_total = if (is.null(bt)) NA_real_ else sum(bt),
    pass_times = fmt(tm), build_times = fmt(bt),
    host = Sys.info()[["nodename"]]), a$out)
log_msg(sprintf("total %.1fs, %s passes, master peak %.0f MB", r$time,
                format(nz(r$diag$passes)), peak_rss_mb()))
