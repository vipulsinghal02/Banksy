# Graphs of the EC2 scale ladder: time, peak memory, planner accuracy, and
# the exact-copy check, from the CSVs that bench_scale.R, memwatch.sh and
# check_copies.R append to.
#
#   Rscript dev/agf-chunked/R/plot_results.R prefix=ec2big_ladder \
#       outdir=dev/agf-chunked/results/figs
#
# Joins each bench row to its memwatch row by (data, M, method); runs that
# died (out of memory) have a memwatch row but no bench row and are drawn
# as crosses at their peak.

source("dev/agf-chunked/R/common.R")
suppressPackageStartupMessages({
    library(ggplot2); library(data.table)
})
a <- parse_args(list(prefix = "ec2big_ladder",
                     dir = "dev/agf-chunked/results",
                     outdir = "dev/agf-chunked/results/figs",
                     ram_gb = 123))
dir.create(a$outdir, showWarnings = FALSE, recursive = TRUE)
f <- function(s) file.path(a$dir, paste0(a$prefix, "_", s, ".csv"))

bench <- fread(f("bench"))
mem <- fread(f("mem"))
cop <- if (file.exists(f("copies"))) fread(f("copies")) else NULL

arg <- function(cmd, key) sub(paste0(".*\\b", key, "=([^ ]+).*"), "\\1", cmd)
mem[, `:=`(data = arg(command, "data"), M = as.integer(arg(command, "M")),
           method = arg(command, "method"),
           num_cores = as.integer(arg(command, "num_cores")))]
mem <- mem[grepl("bench_scale", command)]
# the last memwatch row of each (data, M, method)
mem <- mem[, .SD[.N], by = .(data, M, method)]

dataset <- function(d) ifelse(grepl("abca4", d), "ABCA-4 MERFISH (1,122 genes)",
                              "Xenium Prime 5K (5,000 genes)")
lab <- function(M, method) ifelse(method == "lazy", "lazy operator (M0, irlba)",
                                  sprintf("chunked %s, M%d", method, M))
levs <- c("lazy operator (M0, irlba)", "chunked rsvd, M0", "chunked gram, M0",
          "chunked rsvd, M1", "chunked gram, M1")
cols <- c("#7f7f7f", "#6baed6", "#08519c", "#fd8d3c", "#a63603")
names(cols) <- levs

b <- merge(bench, mem[, .(data, M, method, peak_pss_gb, exit_code)],
           by = c("data", "M", "method"), all.x = TRUE)
b[, `:=`(ds = dataset(data), run = factor(lab(M, method), levels = levs),
         n_m = n_cells / 1e6)]
dead <- mem[!b[, .(data, M, method)], on = c("data", "M", "method")]
if (nrow(dead)) {
    n_of <- unique(bench[, .(data, n_cells)])
    dead <- merge(dead, n_of, by = "data", all.x = TRUE)
    dead[, `:=`(ds = dataset(data), run = factor(lab(M, method), levels = levs),
                n_m = n_cells / 1e6)]
}
fwrite(b, file.path(a$outdir, paste0(a$prefix, "_joined.csv")))

th <- theme_bw(base_size = 12) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95"))
xs <- scale_x_log10(breaks = c(1, 2, 5, 10, 20), name = "cells (millions)")
save <- function(p, name, w = 10, h = 5)
    ggsave(file.path(a$outdir, name), p, width = w, height = h, dpi = 150,
           bg = "white")

# 1. wall time
p <- ggplot(b, aes(n_m, t_total / 60, colour = run)) +
    geom_line() + geom_point(size = 2.2) +
    geom_text(aes(label = num_cores), size = 2.6, vjust = -0.9,
              show.legend = FALSE) +
    facet_wrap(~ds) + xs + scale_y_log10(name = "wall time (minutes)") +
    scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
    labs(caption = "Numbers above points: worker processes.") + th
save(p, "time_vs_cells.png")

# 2. peak memory
p <- ggplot(b, aes(n_m, peak_pss_gb, colour = run)) +
    geom_hline(yintercept = a$ram_gb, linetype = 2, colour = "grey40") +
    geom_line() + geom_point(size = 2.2) +
    { if (nrow(dead)) geom_point(data = dead, shape = 4, size = 4,
                                 stroke = 1.2) } +
    facet_wrap(~ds) + xs + scale_y_continuous(name = "peak memory (GB, PSS)") +
    scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
    labs(caption = sprintf(paste0("Dashed: the machine's %d GB. ",
                                  "Crosses: runs killed for lack of memory."),
                           a$ram_gb)) + th
save(p, "memory_vs_cells.png")

# 3. planner vs measured
pb <- b[!is.na(plan_peak_gb)]
if (nrow(pb)) {
    lim <- range(c(pb$plan_peak_gb, pb$peak_pss_gb), na.rm = TRUE)
    p <- ggplot(pb, aes(plan_peak_gb, peak_pss_gb, colour = run, shape = ds)) +
        geom_abline(slope = 1, intercept = 0, colour = "grey50") +
        geom_abline(slope = 1.25, intercept = 0, colour = "grey75",
                    linetype = 2) +
        geom_point(size = 2.6) + coord_equal(xlim = lim, ylim = lim) +
        scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
        labs(x = "planner's predicted peak (GB)", y = "measured peak (GB)",
             shape = NULL, caption = "Solid: equal. Dashed: 25% above.") + th +
        theme(legend.box = "vertical") + guides(colour = guide_legend(nrow = 2))
    save(p, "planner_vs_measured.png", 8, 7.5)
}

# 4. time split: neighbour search, statistics pass, the rest
tb <- b[method != "lazy"]
if (nrow(tb)) {
    tb <- melt(tb[, .(ds, run, n_m, neighbours = t_neighbors,
                      statistics = t_stats,
                      products = t_total - t_neighbors - t_stats)],
               id.vars = c("ds", "run", "n_m"), variable.name = "part",
               value.name = "sec")
    p <- ggplot(tb, aes(factor(round(n_m, 1)), sec / 60, fill = part)) +
        geom_col() + facet_grid(ds ~ run, scales = "free_y") +
        scale_fill_manual(values = c("#bdbdbd", "#9ecae1", "#3182bd"),
                          name = NULL) +
        labs(x = "cells (millions)", y = "minutes") + th
    save(p, "time_split.png", 12, 6)
}

# 5. exact-copy check
if (!is.null(cop) && nrow(cop)) {
    cop[, `:=`(ds = dataset(data),
               run = factor(lab(M, method), levels = levs))]
    w <- cop[, .(sin_all = max(sin_all), jac = min(jaccard)),
             by = .(ds, run, n_cells)]
    p <- ggplot(w, aes(n_cells / 1e6, sin_all, colour = run)) +
        geom_hline(yintercept = 1e-6, linetype = 2, colour = "grey40") +
        geom_point(size = 2.6, position = position_dodge(width = 0.08)) +
        facet_wrap(~ds) + xs +
        scale_y_log10(name = "worst sin(angle), all 20 PCs, any copy") +
        scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
        labs(caption = "Dashed: pass threshold 1e-6. Rounding floor about 3e-8.") +
        th
    save(p, "copy_check.png")
}
message("wrote figures to ", a$outdir)
