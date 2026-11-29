# Largest-angle sine between two saved embeddings (all PCs, and the top 10),
# for checking that a code change leaves the PCA unchanged.
#   Rscript dev/agf-chunked/R/compare_emb.R a=new.rds b=old.rds label=x out=csv
source("dev/agf-chunked/R/common.R")
a <- parse_args(list(a = "", b = "", label = "", out = ""))
A <- readRDS(a$a); B <- readRDS(a$b)
stopifnot(identical(dim(A), dim(B)))
ss <- function(k) {
    qa <- qr.Q(qr(A[, 1:k])); qb <- qr.Q(qr(B[, 1:k]))
    sqrt(max(0, 1 - min(svd(crossprod(qa, qb), nu = 0, nv = 0)$d)^2))
}
res <- data.frame(label = a$label, sin_all = ss(ncol(A)), sin10 = ss(10),
                  sv_rel = max(abs(sqrt(colSums(A^2)) / sqrt(colSums(B^2)) - 1)))
print(res, digits = 3)
if (nzchar(a$out)) append_csv(res, a$out)
