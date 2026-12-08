#!/usr/bin/env bash
# After the merge queue (tmux session "merge") ends: add the scale results to
# the note for Joseph, commit the results, push to the fork, shut down.
# Asked for by Vipul, 8 Dec 2026. Keys only on the "merge" session.
set -u
cd ~/Banksy
while tmux has-session -t merge 2>/dev/null; do sleep 30; done
echo "merge ended $(date)"
R=dev/agf-chunked/results
Rscript -e '
d <- read.csv("dev/agf-chunked/results/merge_bench.csv")
d <- d[d$tag %in% c("merge_abca4_x123_t800", "merge_vhd_x5_t800"), ]
f <- "dev/agf-chunked/notes/for_joseph.md"
out <- c("", "## Scale results (added automatically when the runs finished)", "",
  "One tissue, M = 1, one process x 16 threads, r8a.4xlarge (16 cores, 123 GB).", "",
  "| run | cells | F | tiles | total | main peak | copy check (worst sin theta, 20 PCs) |",
  "|---|---|---|---|---|---|---|")
for (i in seq_len(nrow(d))) out <- c(out, sprintf("| %s | %s | %s | %d | %.1f min | %.1f GB | %.2g over %d copies |",
  d$tag[i], format(d$n_cells[i], big.mark = ","), format(3 * d$n_genes[i], big.mark = ","), d$tiles[i],
  d$t_total[i] / 60, d$peak_rss_mb[i] / 1024, d$copy_check_worst_sin20[i], d$n_copies[i]))
out <- c(out, "",
  "For comparison: ABCA-4 x123 per-copy gram in November peaked at 118 GB (95 GB main process), 82.8 min;",
  "Visium HD x5 gram with 500-cell chunks on 7 Dec: 75.6 min, 30.5 GB.",
  "Full columns (pass times, read/build/gram split): `results/merge_bench.csv`; memory: `results/merge_mem.csv`.")
cat(out, file = f, sep = "\n", append = TRUE)'
git add $R/merge_bench.csv $R/merge_mem.csv $R/merge_ref_bench.csv dev/agf-chunked/notes/for_joseph.md
cp ~/runs/run_merge.sh ~/runs/watchdog_merge.sh ~/runs/after_merge2.sh dev/agf-chunked/ec2_queues/ && git add dev/agf-chunked/ec2_queues/run_merge.sh dev/agf-chunked/ec2_queues/watchdog_merge.sh dev/agf-chunked/ec2_queues/after_merge2.sh
git commit -q -m "Merge scale test: tiled AGF gram at 20M (ABCA-4, on disk) and 2M (Visium HD) cells; results in the note for Joseph" && \
  git push fork feat-agf-threads && echo "PUSHED $(date)" || echo "COMMIT/PUSH FAILED $(date)"
git log --oneline -1
sleep 20
sudo shutdown -h now
