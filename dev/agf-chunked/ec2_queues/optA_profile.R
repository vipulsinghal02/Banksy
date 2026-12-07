setwd("~/Banksy")
source("dev/agf-chunked/R/common.R"); source("dev/agf-chunked/R/load_data.R")
se <- load_dataset("rds:/home/ubuntu/tiles/abca4_x7.rds", 2000)
Rprof("/home/ubuntu/runs/optA_profile.out", interval = 0.05, line.profiling = FALSE)
r <- run_agf(se, 0.2, 20, c(15, 30), "data", group = "sample", num_cores = 1L,
             method = "gram", M = 1L, chunk_size = 10000L, sparse = FALSE,
             num_threads = 8L)
Rprof(NULL)
p <- summaryRprof("/home/ubuntu/runs/optA_profile.out")
cat("total", r$time, "\n")
print(head(p$by.self, 25))
print(head(p$by.total[grepl("^\"\\.agf|agf_|as.matrix|rbind|\\[|crossprod|sweep", rownames(p$by.total)), ], 30))
