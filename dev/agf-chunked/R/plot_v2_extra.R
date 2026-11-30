# Extra figures for the sparse-block code (EC2, 29-30 November 2026):
#   gate_old_vs_new.png   core-minutes per million cells at ~1M cells, old
#                         (dense builder, GC fix) against new, per sparse mode
#   sweep_cost_accuracy.png  rsvd accuracy against cost on the 20k crops,
#                         with dense-block gram's time for reference
#   hvg_test.png          the crops after HVG selection: time and accuracy
#   matched_10M.png       10M cells with the AGF: accuracy-matched rsvd against
#                         dense-block gram
#
#   Rscript dev/agf-chunked/R/plot_v2_extra.R outdir=dev/agf-chunked/results/figs_v2

source("dev/agf-chunked/R/common.R")
suppressPackageStartupMessages(library(ggplot2))
a <- parse_args(list(dir = "dev/agf-chunked/results",
                     outdir = "dev/agf-chunked/results/figs_v2"))
dir.create(a$outdir, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) read.csv(file.path(a$dir, f), stringsAsFactors = FALSE)
base <- function(p) sub("\\.rds$", "", basename(p))
th <- theme_bw(base_size = 12) + theme(legend.position = "bottom")
save <- function(p, f, w = 9, h = 5.5)
    ggsave(file.path(a$outdir, f), p, width = w, height = h, dpi = 150)

# ---- 1. old vs new at ~1M cells
old <- rbind(rd("ec2big_refit_bench.csv"), rd("ec2big_fix_bench.csv")[, names(rd("ec2big_refit_bench.csv"))])
old <- old[old$tag %in% c("refit2", "refit3", "refit4", "refit6", "fix_gc_knn"), ]
old$mode <- "old (dense builder)"
new <- rd("ec2v2_gate_bench.csv")
new$mode <- paste0("new, sparse = ", new$sparse)
keep <- c("data", "n_cells", "M", "method", "num_cores", "t_total", "mode")
d <- rbind(old[, keep], new[, keep])
d$data <- ifelse(grepl("abca", d$data), "ABCA-4 (1.1M)", "Xenium (1.0M)")
d$key <- paste0(d$data, ", M = ", d$M, ", ", d$method)
okkeys <- unique(paste0(ifelse(grepl("abca", old$data), "ABCA-4 (1.1M)", "Xenium (1.0M)"),
                        ", M = ", old$M, ", ", old$method))
d <- d[d$key %in% okkeys, ]
d$cmin <- d$t_total * d$num_cores / 60 / (d$n_cells / 1e6)
d$mode <- factor(d$mode, levels = c("old (dense builder)", "new, sparse = FALSE",
                                    "new, sparse = auto", "new, sparse = TRUE"))
p <- ggplot(d, aes(key, cmin, fill = mode)) +
    geom_col(position = position_dodge(width = 0.85), width = 0.8) +
    coord_flip() + th + labs(x = NULL, fill = NULL,
    y = "core-minutes per million cells (wall time x workers)",
    title = "Old against new chunk builder at about one million cells",
    subtitle = "rsvd at its defaults (n_iter 4, oversample 10). Old: dense builder after the GC fix.")
save(p, "gate_old_vs_new.png", 10, 5.5)

# ---- 2. sweep: accuracy against cost on the crops
sw <- rd("ec2v2_sweep_agreement.csv"); sw <- sw[sw$k == 20, ]
sw$crop <- ifelse(grepl("^vhd", sw$label), "Visium HD crop", "MOSTA crop")
sw$M <- sub(".*_M([01])_.*", "\\1", sw$label)
sw$it <- as.integer(sub(".*_it([0-9]+)_.*", "\\1", sw$label))
sw$ov <- as.integer(sub(".*_ov([0-9]+)_.*", "\\1", sw$label))
sb <- rd("ec2v2_sweep_bench.csv")
sb$crop <- ifelse(grepl("vhd", sb$data), "Visium HD crop", "MOSTA crop")
sw <- merge(sw, sb[, c("crop", "M", "n_iter", "oversample", "t_total")],
            by.x = c("crop", "M", "it", "ov"), by.y = c("crop", "M", "n_iter", "oversample"))
g5 <- rd("ec2v5_bench.csv"); g5 <- g5[grepl("crop_x1.rds", g5$data), ]
g5$crop <- ifelse(grepl("vhd", g5$data), "Visium HD crop", "MOSTA crop")
sw$panel <- paste0(sw$crop, ", M = ", sw$M); g5$panel <- paste0(g5$crop, ", M = ", g5$M)
p <- ggplot(sw, aes(t_total, pmax(sin_k, 1e-6), label = paste0(it, ",", ov))) +
    geom_vline(data = g5, aes(xintercept = t_total), linetype = 2, colour = "grey30") +
    geom_hline(yintercept = 1e-2, colour = "firebrick", linetype = 3) +
    geom_point(size = 2.5) + geom_text(vjust = -0.8, size = 3.2) +
    scale_y_log10() + facet_wrap(~panel, scales = "free_x") + th +
    labs(x = "seconds (rsvd: 4 workers; dashed line: gram with dense blocks, 1 process x 16 BLAS threads)",
         y = "sin of largest angle, top 20 PCs, vs gram",
         title = "rsvd on 20k-cell whole-transcriptome crops: accuracy against cost",
         subtitle = "Labels: n_iter, oversample. Dotted red line: sin = 0.01.")
save(p, "sweep_cost_accuracy.png", 10, 7)

# ---- 3. HVG test
hv <- rd("ec2v4_hvg_agreement.csv"); hv <- hv[hv$k == 20, ]
hv$h <- sub("_M1_.*", "", hv$label)
hv$cfg <- sub(".*_rsvd_(it[0-9]+_ov[0-9]+)_.*", "\\1", hv$label)
hb <- rd("ec2v4_hvg_bench.csv"); hb <- hb[hb$method == "rsvd", ]
hb$h <- base(hb$data); hb$cfg <- paste0("it", hb$n_iter, "_ov", hb$oversample)
hv <- merge(hv, hb[, c("h", "cfg", "t_total")], by = c("h", "cfg"))
gd <- rd("ec2v5_bench.csv"); gd$h <- base(gd$data); gd <- gd[gd$h %in% hv$h, ]
nm <- function(h) paste0(ifelse(grepl("vhd", h), "Visium HD", "MOSTA"), ", ",
                         sub(".*hvg", "", h), " HVGs")
hv$set <- nm(hv$h); gd$set <- nm(gd$h)
hv$cfg <- factor(sub("it([0-9]+)_ov([0-9]+)", "rsvd \\1, \\2", hv$cfg),
                 levels = c("rsvd 4, 10", "rsvd 8, 40", "rsvd 16, 40"))
p <- ggplot(hv, aes(t_total, jaccard, colour = cfg)) +
    geom_vline(data = gd, aes(xintercept = t_total), linetype = 2) +
    geom_point(size = 3) + facet_wrap(~set, scales = "free_x") + ylim(0, 1) + th +
    labs(x = "seconds (rsvd: 8 workers; dashed line: gram with dense blocks, exact)",
         y = "kNN overlap with gram (Jaccard, k = 20)", colour = NULL,
         title = "After HVG selection rsvd does not reach gram's answer, and is slower")
save(p, "hvg_test.png", 10, 6.5)

# ---- 4. 10M at equal accuracy
v4 <- rd("ec2v4_bench.csv"); v4 <- v4[v4$n_cells > 5e6, ]
v4$set <- base(v4$data)
r <- data.frame(set = v4$set, method = paste0("rsvd, n_iter ", v4$n_iter, ", oversample 40"),
                hours = v4$t_total / 3600, workers = v4$num_cores)
gr <- rd("ec2v2_bench.csv"); gr <- gr[gr$method == "gram" & base(gr$data) == "abca4_x62", ]
g5x <- rd("ec2v5_bench.csv"); g5x <- g5x[base(g5x$data) == "xen_x158", ]
g <- data.frame(set = c("abca4_x62", "xen_x158"), method = "gram (exact)",
                hours = c(gr$t_total, g5x$t_total) / 3600,
                workers = c(gr$num_cores, g5x$num_cores))
dd <- rbind(r, g)
lab <- c(abca4_x62 = "ABCA-4 MERFISH\n10.1M, 1,122 genes", xen_x158 = "Xenium 5K\n10.0M, 5,000 genes",
         vhd_x25 = "Visium HD\n9.8M, 17,213 genes", mos_x153 = "MOSTA Stereo-seq\n10.0M, 20,209 genes")
dd$set <- factor(lab[dd$set], levels = lab)
dd$method <- ifelse(grepl("gram", dd$method), "gram (exact)", "rsvd, accuracy-matched")
p <- ggplot(dd, aes(set, hours, fill = method)) +
    geom_col(position = position_dodge(preserve = "single"), width = 0.75) +
    geom_text(aes(label = paste0(sprintf("%.1f", hours), " h\n", workers, " w")),
              position = position_dodge(width = 0.75), vjust = -0.2, size = 3.2) +
    expand_limits(y = max(dd$hours) * 1.2) + th +
    labs(x = NULL, y = "wall-clock hours", fill = NULL,
         title = "Ten million cells with the AGF, at equal accuracy",
         subtitle = "rsvd: 8 iterations (ABCA-4, Xenium) or 16 (Visium HD, MOSTA). gram not run on the whole-transcriptome panels.")
save(p, "matched_10M.png", 10, 5.5)
cat("wrote extra figures to", a$outdir, "\n")
