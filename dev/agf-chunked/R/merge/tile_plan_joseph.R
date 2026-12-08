# Step 1 of the merge prototype (run with R_LIBS=~/Rlib_joseph): Joseph's
# certified spatial tile plan. For each tile, the cells to read: its core
# cells, then the halo that holds every core cell's k nearest neighbours.
#   Rscript tile_plan_joseph.R data=rds:... tiles=16 k=30 out=plan.rds
source("dev/agf-chunked/R/common.R")
source("dev/agf-chunked/R/load_data.R")
a <- parse_args(list(data = "", tiles = 16, k = 30, out = ""))
stopifnot(exists(".spatial_tile_plan", envir = asNamespace("Banksy")))
se <- load_dataset(a$data)
coords <- as.matrix(SpatialExperiment::spatialCoords(se))
t0 <- proc.time()[["elapsed"]]
plan <- Banksy:::.spatial_tile_plan(coords, as.integer(a$tiles), as.integer(a$k))
tiles <- lapply(seq_along(plan$cores), function(i) {
    core <- plan$cores[[i]]
    nn <- plan$neighbors(i)
    halo <- Banksy:::banksy_tile_remap(nn$id, core)
    list(core = core, read = c(core, halo))
})
t_plan <- proc.time()[["elapsed"]] - t0
saveRDS(list(tiles = tiles, k = a$k, t_plan = t_plan), a$out)
log_msg(sprintf("%d tiles, core %d..%d, read/core %.2f, %.1fs", length(tiles),
    min(lengths(lapply(tiles, `[[`, "core"))), max(lengths(lapply(tiles, `[[`, "core"))),
    sum(lengths(lapply(tiles, `[[`, "read"))) / ncol(se), t_plan))
