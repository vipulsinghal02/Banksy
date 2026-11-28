# Spatial picture of a tiled dataset coloured by clusters of a PCA embedding.
#
# Clusters: k-means on the embedding (k centres fitted on a random subset of
# cells, then every cell assigned to its nearest centre). On exact tiles
# (make_tiles.R noise=none layout=separate) every copy then shows the same
# clusters in the same places, which is the exact-copy property made visible.
#
#   Rscript dev/agf-chunked/R/plot_spatial.R tiles=~/tiles/abca4_x7.rds \
#       emb=~/tiles/emb_abca4_x7_M1_gram.rds out=fig.png title="ABCA-4 x7"
#
# emb2= adds a second panel from another embedding (e.g. M = 0 next to
# M = 1), clustered the same way; label= and label2= name the panels;
# stack=TRUE puts the two panels one above the other. copies=N plots only
# the first N copies. Labels may not contain '=' or ','.

source("dev/agf-chunked/R/common.R")
suppressPackageStartupMessages({
    library(ggplot2); library(scattermore); library(patchwork)
})

a <- parse_args(list(tiles = "", emb = "", emb2 = "", out = "spatial.png",
                     k = 12, n_fit = 200000, seed = 1, title = "",
                     label = "", label2 = "", width = 12, height = 0,
                     pointsize = 0, copies = 0, stack = FALSE))
se <- readRDS(path.expand(a$tiles))
xy <- SpatialExperiment::spatialCoords(se)[, 1:2]
tile <- SummarizedExperiment::colData(se)$tile
keep <- if (a$copies > 0 && !is.null(tile)) tile <= a$copies else
    rep(TRUE, nrow(xy))

pal <- c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b",
         "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#393b79", "#ad494a",
         "#637939", "#e7ba52", "#7b4173", "#3182bd", "#31a354", "#843c39",
         "#de9ed6", "#636363")

cluster <- function(emb) {
    set.seed(a$seed)
    fit <- sample(nrow(emb), min(a$n_fit, nrow(emb)))
    km <- stats::kmeans(emb[fit, ], centers = a$k, iter.max = 50, nstart = 3)
    # nearest centre for every cell
    nn <- dbscan::kNN(km$centers, k = 1, query = emb)$id[, 1]
    # order clusters by size so colours are stable between panels
    factor(match(nn, order(-tabulate(nn, a$k))))
}

panel <- function(emb_path, label) {
    emb <- readRDS(path.expand(emb_path))
    stopifnot(nrow(emb) == nrow(xy))
    cl <- cluster(emb)
    d <- data.frame(x = xy[keep, 1], y = xy[keep, 2], cl = cl[keep])
    ps <- if (a$pointsize > 0) a$pointsize else
        max(0.6, 3.2 - 0.4 * log10(sum(keep)))
    ggplot(d, aes(x, y, colour = cl)) +
        geom_scattermore(pointsize = ps, pixels = c(2400, 2400)) +
        scale_colour_manual(values = pal, name = "cluster") +
        coord_equal() + theme_void(base_size = 11) +
        guides(colour = guide_legend(override.aes = list(size = 3))) +
        labs(subtitle = label)
}

p <- panel(a$emb, a$label)
if (nzchar(a$emb2)) p <- p + panel(a$emb2, a$label2) +
    plot_layout(guides = "collect", ncol = if (a$stack) 1 else 2)
p <- p + plot_annotation(title = a$title)

rx <- diff(range(xy[keep, 1])); ry <- diff(range(xy[keep, 2]))
h <- if (a$height > 0) a$height else
    min(14, max(3, a$width * ry / rx * (if (!nzchar(a$emb2)) 1 else if (a$stack) 2 else 0.5) + 1))
ggsave(a$out, p, width = a$width, height = h, dpi = 150, bg = "white")
message("wrote ", a$out, sprintf(" (%d cells)", sum(keep)))
