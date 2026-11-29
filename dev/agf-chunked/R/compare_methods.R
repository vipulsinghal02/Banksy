# How close is the chunked iterative method (rsvd) to the exact covariance
# method (gram), and the sparse-operator method (lazy) to gram, on the same
# data? Compares two saved embeddings (bench_scale.R save_emb=) on the cells
# of copy 1 of an exact tiling (all copies are identical, so copy 1 stands
# for all of them).
#
# Reports, for the leading k = 5, 10, 20 PCs:
#   sin_k     sine of the largest principal angle between the two k-dim
#             subspaces of cell space spanned by the PCs (0 = same subspace);
#   cor_min   smallest |correlation| between matching PCs among the first k;
#   var_rel   relative difference of the variance captured by the k PCs.
# And, on the 20-dim embeddings:
#   jaccard   mean overlap of each cell's 20 nearest neighbours;
#   ari       adjusted Rand index between Leiden clusterings of the two
#             kNN graphs (same seed), and, as a yardstick, between two
#             Leiden runs on the reference graph that differ only in seed.
#
#   Rscript dev/agf-chunked/R/compare_methods.R tiles=~/tiles/abca4_x7.rds \
#       a=~/tiles/emb_abca4_x7_M1_rsvd.rds b=~/tiles/emb_abca4_x7_M1_gram.rds \
#       label=ABCA4_M1_rsvd_vs_gram out=dev/agf-chunked/results/method_agreement.csv

source("dev/agf-chunked/R/common.R")
suppressPackageStartupMessages({ library(data.table); library(igraph) })
a <- parse_args(list(tiles = "", a = "", b = "", label = "", knn_k = 20,
                     res = 1, seed = 1,
                     out = "dev/agf-chunked/results/method_agreement.csv"))
se <- readRDS(path.expand(a$tiles))
keep <- SummarizedExperiment::colData(se)$tile == 1
rm(se); invisible(gc())
A <- readRDS(path.expand(a$a))[keep, , drop = FALSE]
B <- readRDS(path.expand(a$b))[keep, , drop = FALSE]
stopifnot(identical(dim(A), dim(B)))

sub_sin <- function(k) {
    qa <- qr.Q(qr(A[, 1:k])); qb <- qr.Q(qr(B[, 1:k]))
    s <- svd(crossprod(qa, qb), nu = 0, nv = 0)$d
    sqrt(max(0, 1 - min(s)^2))
}
rows <- lapply(c(5, 10, 20), function(k) data.frame(
    k = k, sin_k = sub_sin(k),
    cor_min = min(abs(diag(cor(A[, 1:k], B[, 1:k])))),
    var_rel = sum(A[, 1:k]^2) / sum(B[, 1:k]^2) - 1))
pc <- do.call(rbind, rows)

kn <- function(E) dbscan::kNN(E, k = a$knn_k)$id
ka <- kn(A); kb <- kn(B)
jac <- mean(vapply(seq_len(nrow(ka)), function(i) {
    x <- ka[i, ]; y <- kb[i, ]
    length(intersect(x, y)) / length(union(x, y))
}, numeric(1)))

graph_of <- function(id) {
    n <- nrow(id)
    g <- graph_from_edgelist(cbind(rep(seq_len(n), ncol(id)), as.vector(id)),
                             directed = FALSE)
    simplify(g)
}
leiden <- function(g, seed) {
    set.seed(seed)
    as.integer(membership(cluster_leiden(g, objective_function = "modularity",
                              resolution = a$res, n_iterations = 5)))
}
ga <- graph_of(ka); gb <- graph_of(kb)
cb1 <- leiden(gb, a$seed); cb2 <- leiden(gb, a$seed + 1)
ca <- leiden(ga, a$seed)
ari <- aricode::ARI(ca, cb1)
ari_seed <- aricode::ARI(cb1, cb2)

res <- data.frame(label = a$label, n_cells = nrow(A), pc,
                  jaccard = jac, ari = ari, ari_seed_yardstick = ari_seed,
                  n_clusters_a = length(unique(ca)),
                  n_clusters_b = length(unique(cb1)))
print(res, digits = 3)
fwrite(res, a$out, append = file.exists(a$out))
