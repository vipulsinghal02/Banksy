#!/usr/bin/env bash
# Option A on the r8a.4xlarge (7 Dec 2026): what the r5a.2xlarge could not show.
#   A. gram, dense blocks, one process, num_threads 1/4/8/16 (OpenMP builder +
#      BLAS), whole-transcriptome crops with and without the AGF, and the 1.1M
#      ABCA-4 tile against 16 forked workers.
#   B. a fair rsvd comparison: 16 workers (the sweep used 4), n_iter 16 and 32,
#      oversample 40, on the same crops.
# Retry rule: no retries except after an out-of-memory kill (exit 137), once,
# with half the threads/workers; anything else is logged and skipped.
set -u
cd ~/Banksy
unset OPENBLAS_NUM_THREADS
export HDF5_USE_FILE_LOCKING=FALSE
R=dev/agf-chunked/results
T=$HOME/tiles
E=$HOME/tiles/r8a_emb
mkdir -p $E
log() { echo "== $* $(date +%T)"; }

# b src M method cores threads chunk [n_iter oversample]
b() {
  local src=$1 M=$2 m=$3 nc=$4 nt=$5 cs=$6 it=${7:-4} ov=${8:-10}
  local tag=r8a_${src}_M${M}_${m}_c${nc}_t${nt}_k${cs}_i${it}
  log "bench $tag"
  dev/agf-chunked/memwatch.sh $R/r8a_mem.csv -- Rscript dev/agf-chunked/R/bench_scale.R \
      data=rds:$T/$src.rds M=$M method=$m group=TRUE num_cores=$nc num_threads=$nt \
      chunk_size=$cs sparse=FALSE n_iter=$it oversample=$ov tag=$tag \
      save_emb=$E/$tag.rds out=$R/r8a_bench.csv 2>&1 | grep -E "total|rror"
  [ -e $E/$tag.rds ] && return 0
  if tail -1 $R/r8a_mem.csv | grep -q ",137,"; then
    log "OOM $tag: cancelled, review later"
  else
    log "FAILED (not out of memory) $tag: cancelled, review later"
  fi
  return 1
}

# A. gram, one process
for src in vhd_crop_x1 mos_crop_x1; do
  for M in 1 0; do
    for t in 16 8 4 1; do b $src $M gram 1 $t 500; done
    b $src $M gram 1 16 2000
  done
done
for t in 16 1; do b abca4_x7 1 gram 1 $t 10000; done
b abca4_x7 1 gram 16 1 10000          # today's way: 16 forked workers
# B. rsvd on the whole machine
for src in vhd_crop_x1 mos_crop_x1; do
  for it in 16 32; do b $src 1 rsvd 16 1 1000 $it 40; done
done
log "bench done"

# equality of the gram embeddings across thread counts (against 16 threads)
for set in vhd_crop_x1_M1 vhd_crop_x1_M0 mos_crop_x1_M1 mos_crop_x1_M0 abca4_x7_M1; do
  ref=$E/r8a_${set}_gram_c1_t16_k500_i4.rds
  [ -e $ref ] || ref=$E/r8a_${set}_gram_c1_t16_k10000_i4.rds
  [ -e $ref ] || continue
  for f in $E/r8a_${set}_gram_*.rds; do
    [ "$f" = "$ref" ] && continue
    Rscript -e 'a <- readRDS(commandArgs(TRUE)[1]); b <- readRDS(commandArgs(TRUE)[2]);
      q1 <- qr.Q(qr(a)); q2 <- qr.Q(qr(b)); s <- sqrt(max(0, 1 - min(svd(crossprod(q1, q2))$d)^2));
      cat(basename(commandArgs(TRUE)[2]), s, "\n")' $ref $f >> $R/r8a_equality.txt
  done
done
log "r8a done"
