#!/usr/bin/env bash
# Option A benchmark (7 Dec 2026): gram, dense blocks, one process with
# num_threads OpenMP/BLAS threads, on the r8a.2xlarge (8 cores, 62 GB).
# Retry rule: only after an out-of-memory kill (exit 137), at most 2 retries
# with half the workers, within one normal run's time; else cancel and go on.
set -u
cd ~/Banksy
unset OPENBLAS_NUM_THREADS
export HDF5_USE_FILE_LOCKING=FALSE
R=dev/agf-chunked/results
T=$HOME/tiles
E=$HOME/tiles/optA_emb
mkdir -p $E
log() { echo "== $* $(date +%T)"; }

# b src M cores threads chunk budget_min
b() {
  local src=$1 M=$2 nc=$3 nt=$4 cs=$5 budget=$6
  local tag=optA_${src}_M${M}_c${nc}_t${nt}_k${cs}
  local start=$(date +%s)
  for attempt in 1 2 3; do
    log "bench $tag chunk=$cs (attempt $attempt)"
    dev/agf-chunked/memwatch.sh $R/optA_mem.csv -- Rscript dev/agf-chunked/R/bench_scale.R \
        data=rds:$T/$src.rds M=$M method=gram group=TRUE num_cores=$nc num_threads=$nt \
        chunk_size=$cs sparse=FALSE tag=$tag save_emb=$E/$tag.rds out=$R/optA_bench.csv 2>&1 \
        | grep -E "total|rror"
    [ -e $E/$tag.rds ] && return 0
    if ! tail -1 $R/optA_mem.csv | grep -q ",137,"; then
      log "FAILED (not out of memory) $tag: cancelled, review later"; return 1
    fi
    if [ $(( ($(date +%s) - start) / 60 )) -ge $budget ] || [ $attempt = 3 ] || [ $nc -le 1 ]; then
      log "OOM $tag, retry budget used: cancelled, review later"; return 1
    fi
    sleep 20
    nc=$(( nc / 2 )); tag=optA_${src}_M${M}_c${nc}_t${nt}_k${cs}
  done
}

# Reduced plan (7 Dec, 11:05 pm PST): this box is an r5a.2xlarge (EPYC 7571,
# AVX2, 4 cores x 2 threads), where the gram multiply is ~15x slower than on the
# r8a.4xlarge; the full plan would not finish before the watchdog's deadline.
# vhd M1, 1 thread, chunk 500 was already measured (optA_bench.csv).
for t in 2 4 8; do b vhd_crop_x1 1 1 $t 500 60; done
b vhd_crop_x1 1 1 8 2000 40
for t in 1 4 8; do b vhd_crop_x1 0 1 $t 500 30; done
for t in 1 2 4 8; do b abca4_x7 1 1 $t 10000 20; done
for t in 1 8; do b mos_crop_x1 0 1 $t 500 40; done
for t in 1 8; do b mos_crop_x1 1 1 $t 500 60; done
# workers (num_threads falls back to 1 per worker, with a warning)
b vhd_crop_x1 0 2 4 500 30
log "bench done"

# equality across thread counts and worker splits (against 1 thread)
for set in vhd_crop_x1_M1 vhd_crop_x1_M0 mos_crop_x1_M1 mos_crop_x1_M0 abca4_x7_M1; do
  ref=$(ls $E/optA_${set}_c1_t1_k*.rds 2>/dev/null | head -1)
  [ -n "$ref" ] && [ -e "$ref" ] || continue
  for f in $E/optA_${set}_c*_t*.rds; do
    [ "$f" = "$ref" ] && continue
    Rscript -e 'a <- readRDS(commandArgs(TRUE)[1]); b <- readRDS(commandArgs(TRUE)[2]);
      q1 <- qr.Q(qr(a)); q2 <- qr.Q(qr(b)); s <- sqrt(max(0, 1 - min(svd(crossprod(q1, q2))$d)^2));
      cat(sprintf("%s,%s,%.3e\n", basename(commandArgs(TRUE)[1]), basename(commandArgs(TRUE)[2]), s))' \
      $ref $f >> $R/optA_equality.csv
  done
done
log "optA done"
