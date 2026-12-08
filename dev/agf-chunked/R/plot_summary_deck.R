# Figures for docs/src/banksy_pca_summary.tex (8 December 2026).
suppressPackageStartupMessages(library(ggplot2))
out <- "dev/agf-chunked/docs/src/figures"
th <- theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(), legend.position = "top",
        plot.title = element_text(face = "bold", size = 13))
cols <- c(ours = "#E15759", joseph = "#4E79A7", other = "#9C9C9C")

# 1. Joseph against us at 1M, M = 0, one tissue
d <- data.frame(
  data = rep(c("ABCA-4 x7 (1.1M cells, in memory)", "Xenium x16 (1.0M cells, on disk)"), each = 3),
  run = rep(c("his Lanczos (tiles)", "his Gram (tiles)", "our gram"), 2),
  who = rep(c("joseph", "joseph", "ours"), 2),
  s = c(13.4, 14.4, 115.0, 28.9, 94.8, 196.5))
d$run <- factor(d$run, levels = rev(c("his Lanczos (tiles)", "his Gram (tiles)", "our gram")))
p <- ggplot(d, aes(run, s, fill = who)) + geom_col(width = 0.65) +
  geom_text(aes(label = paste0(round(s), " s")), hjust = -0.15, size = 4) +
  coord_flip() + facet_wrap(~data, ncol = 1) +
  scale_fill_manual(values = cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = NULL, y = "seconds (PCA, excluding loading)") + th
ggsave(file.path(out, "sum_joseph_1M.png"), p, width = 7, height = 4.2, dpi = 200)

# 2. 2M run: crop against 2M, time split and memory
d <- data.frame(
  run = rep(c("20k crop", "2M cells (98x)"), each = 4),
  part = rep(c("neighbours", "statistics", "gram (multiply + build)", "embedding"), 2),
  s = c(3.7, 3.1, 96.7, 1.8, 62.8, 317.4, 3709.8, 428.9))
d$part <- factor(d$part, levels = rev(c("neighbours", "statistics", "gram (multiply + build)", "embedding")))
d$min <- d$s / 60
p <- ggplot(d[d$run == "2M cells (98x)", ], aes(x = "2M cells", y = min, fill = part)) +
  geom_col(width = 0.5) + coord_flip() +
  scale_fill_manual(values = c("neighbours" = "#BAB0AC", "statistics" = "#F2CF5B",
                               "gram (multiply + build)" = "#E15759", "embedding" = "#9C7FC9")) +
  labs(x = NULL, y = "minutes", fill = NULL, title = "2M cells: 75.6 min in all") + th
ggsave(file.path(out, "sum_2M_split.png"), p, width = 7, height = 2.4, dpi = 200)

m <- data.frame(cells = c(2e4, 1967715), gb = c(24.4, 30.5), lab = c("20k: 24.4 GB", "2M: 30.5 GB"))
p <- ggplot(m, aes(cells, gb)) + geom_hline(yintercept = 21.3, linetype = 2, colour = "#E15759") +
  annotate("text", x = 3e4, y = 19.3, label = "G alone: 21.3 GB (F = 51,639)", hjust = 0,
           colour = "#E15759", size = 3.8) +
  geom_line(colour = "grey40") + geom_point(size = 3) +
  geom_text(aes(label = lab), vjust = -1, size = 3.8) +
  scale_x_log10(labels = c("10k", "100k", "1M", "10M"), breaks = c(1e4, 1e5, 1e6, 1e7),
                limits = c(1e4, 1e7)) +
  scale_y_continuous(limits = c(0, 40)) +
  labs(x = "cells (log scale)", y = "peak memory, GB", title = "Memory is set by G, not by cells") + th
ggsave(file.path(out, "sum_2M_memory.png"), p, width = 5, height = 3.6, dpi = 200)

# 3. The road to 106 s on the Visium HD crop, M = 1 (one process unless noted)
d <- data.frame(
  step = c("sparse blocks, 4 workers\n(29 Nov)", "dense blocks, 1 process\n(30 Nov)",
           "16 threads, R row statistics\n(7 Dec)", "C++ builder + row statistics\n(7 Dec)",
           "rsvd 16 it, 16 workers\n(C++ code)"),
  s = c(NA, 203, 154, 106, 69),
  who = c("other", "ours", "ours", "ours", "other"))
d <- d[!is.na(d$s), ]
d$step <- factor(d$step, levels = d$step)
p <- ggplot(d, aes(step, s, fill = who)) + geom_col(width = 0.6) +
  geom_text(aes(label = paste0(s, " s")), vjust = -0.4, size = 4) +
  scale_fill_manual(values = cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "seconds", title = "Visium HD crop, 20k cells, with the AGF (F = 51,639)") + th
ggsave(file.path(out, "sum_crop_road.png"), p, width = 8, height = 3.6, dpi = 200)
