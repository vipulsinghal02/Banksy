# Subset a crop tile to its n most variable genes (variance of the log-normalised
# "data" assay, the same simple rule as load_data.R's normalise_hvg).
#   Rscript hvg_subset.R in.rds n out.rds
args <- commandArgs(TRUE); inp <- args[1]; n <- as.integer(args[2]); out <- args[3]
suppressPackageStartupMessages(library(SpatialExperiment))
se <- readRDS(inp)
x <- assay(se, "data")
m <- Matrix::rowMeans(x); v <- Matrix::rowMeans(x * x) - m * m
keep <- order(v, decreasing = TRUE)[seq_len(min(n, nrow(se)))]
se <- se[sort(keep), ]
saveRDS(se, out)
cat(inp, "->", out, ":", nrow(se), "genes,", ncol(se), "cells\n")
