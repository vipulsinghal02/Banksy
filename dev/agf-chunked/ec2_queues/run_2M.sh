#!/usr/bin/env bash
# 2M-cell whole-transcriptome check on the r8a.4xlarge (Vipul, 7 Dec 2026):
# does one-process gram (C++ builder, 16 threads) scale linearly in time and
# memory from the 20k crop to 2M cells, and how does it compare with
# accuracy-matched rsvd (16 iterations, oversample 40, 16 workers)?
# Data: Visium HD 8 um, 5 exact copies (1,967,715 cells, 17,213 genes, F =
# 51,639 with the AGF), expression in memory (dgCMatrix).
# Retry rule: none, except once after an out-of-memory kill with half the
# threads/workers; anything else is logged and skipped.
set -u
cd ~/Banksy
unset OPENBLAS_NUM_THREADS
export HDF5_USE_FILE_LOCKING=FALSE
R=dev/agf-chunked/results
T=$HOME/tiles
E=$HOME/tiles/r2M_emb
mkdir -p $E
log() { echo "== $* $(date +%T)"; }
lscpu | grep -E "Model name|^CPU\(s\)"; free -g | head -2

# b src M method cores threads chunk n_iter oversample
b() {
  local src=$1 M=$2 m=$3 nc=$4 nt=$5 cs=$6 it=${7:-4} ov=${8:-10}
  local tag=r2M_${src}_M${M}_${m}_c${nc}_t${nt}_i${it}
  for attempt in 1 2; do
    log "bench $tag (attempt $attempt)"
    dev/agf-chunked/memwatch.sh $R/r2M_mem.csv -- Rscript dev/agf-chunked/R/bench_scale.R \
        data=rds:$T/$src.rds M=$M method=$m group=TRUE num_cores=$nc num_threads=$nt \
        chunk_size=$cs sparse=FALSE n_iter=$it oversample=$ov tag=$tag \
        save_emb=$E/$tag.rds out=$R/r2M_bench.csv 2>&1 | grep -E "total|rror"
    [ -e $E/$tag.rds ] && return 0
    if ! tail -1 $R/r2M_mem.csv | grep -q ",137,"; then
      log "FAILED (not out of memory) $tag: cancelled, review later"; return 1
    fi
    [ $attempt = 2 ] && { log "OOM twice $tag: cancelled, review later"; return 1; }
    sleep 30
    if [ $nc -gt 1 ]; then nc=$(( nc / 2 )); else nt=$(( nt / 2 )); fi
    tag=r2M_${src}_M${M}_${m}_c${nc}_t${nt}_i${it}
  done
}

# 1. the crop with the new code (the scaling reference)
b vhd_crop_x1 1 gram 1 16 500
# 2. 2M: gram, one process x 16 threads
b vhd_x5 1 gram 1 16 500
# 3. 2M: rsvd, accuracy-matched, 16 workers
b vhd_x5 1 rsvd 16 1 1000 16 40
log "bench done"

# 4. gram against rsvd on copy 1 (no copy check: its reference would be a
# second gram run on 787k cells, about an hour, and chunking is already
# tested; gram is exact)
G=$E/r2M_vhd_x5_M1_gram_c1_t16_i4.rds
Rv=$(ls $E/r2M_vhd_x5_M1_rsvd_*.rds 2>/dev/null | head -1)
if [ -e $G ] && [ -n "$Rv" ]; then
  log "compare rsvd vs gram 2M"
  Rscript dev/agf-chunked/R/compare_methods.R tiles=$T/vhd_x5.rds a=$Rv b=$G \
      label=vhd_x5_M1_rsvd_it16_ov40_vs_gram out=$R/r2M_agreement.csv 2>&1 | tail -3
fi
log "r2M done"
