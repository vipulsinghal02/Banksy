# Pick num_cores for a run at a larger n from the same method's measured run
# at a smaller n (EC2 ladder). Prints one integer.
#
# Model: peak = master + cores * worker, where
#   master  = the bench's master peak RSS at the smaller n, scaled by n;
#   worker  = (measured peak - master) / cores at the smaller n.
# Uses as many cores (at most max_cores) as keep the predicted peak within
# budget_gb; never fewer than min_cores, so a run that cannot fit is still
# attempted and its failure recorded.
#
#   Rscript dev/agf-chunked/R/choose_cores.R prev=abca4_x31 new_n=10079836 \
#       M=1 method=rsvd

source("dev/agf-chunked/R/common.R")
suppressPackageStartupMessages(library(data.table))
a <- parse_args(list(prev = "", new_n = 0, M = 1, method = "rsvd",
                     budget_gb = 95, max_cores = 16, min_cores = 2,
                     dir = "dev/agf-chunked/results", prefix = "ec2big_ladder",
                     default = 8))
b <- fread(file.path(a$dir, paste0(a$prefix, "_bench.csv")))
m <- fread(file.path(a$dir, paste0(a$prefix, "_mem.csv")))
key <- paste0("tiles/", a$prev, ".rds")
bb <- b[grepl(key, data, fixed = TRUE) & M == a$M & method == a$method]
mm <- m[grepl(key, command, fixed = TRUE) &
        grepl(paste0("M=", a$M, " "), command, fixed = TRUE) &
        grepl(paste0("method=", a$method, " "), command, fixed = TRUE) &
        exit_code == 0]
if (!nrow(bb) || !nrow(mm)) { cat(a$default, "\n"); quit(save = "no") }
bb <- bb[.N]; mm <- mm[.N]
master <- bb$peak_rss_master_mb / 1024 * a$new_n / bb$n_cells
worker <- max(0.5, (mm$peak_pss_gb - bb$peak_rss_master_mb / 1024) /
                   bb$num_cores)
cores <- floor((a$budget_gb - master) / worker)
cores <- as.integer(max(a$min_cores, min(a$max_cores, cores)))
message(sprintf("%s M=%d %s: master %.0f GB at %.1fM cells, %.1f GB/worker -> %d cores",
                a$prev, a$M, a$method, master, a$new_n / 1e6, worker, cores))
cat(cores, "\n")
