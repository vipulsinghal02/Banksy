#!/usr/bin/env bash
# Merge scale test (8 Dec 2026, r8a.4xlarge): Joseph's tile plan feeding our
# C++ AGF chunk builder, one tissue, M = 1, one process x 16 threads.
#   1. ABCA-4 x123 (20.0M cells, expression on disk via BPCells), 800 tiles.
#      November's per-copy gram here peaked at 118 GB (95 GB main process).
#      Check: exact copies, so every copy's rows must equal copy 1's.
#   2. Visium HD x5 (2.0M cells, whole transcriptome, F = 51,639), 800 tiles,
#      against yesterday's 75.6 min with 500-cell chunks. Copy check, plus
#      sin theta against yesterday's per-copy run (a different problem: ~1%).
# No retries: a failure is logged ("cancelled, review later") and skipped.
set -u
cd ~/Banksy
export HDF5_USE_FILE_LOCKING=FALSE
unset OPENBLAS_NUM_THREADS
R=dev/agf-chunked/results
T=$HOME/tiles
E=$HOME/tiles/merge_emb
log() { echo "== $* $(date +%T)"; }
lscpu | grep -E "Model name|^CPU\(s\)"; free -g | head -2

one() {  # src tiles [ref]
  local src=$1 nt=$2 ref=${3:-}
  local tag=merge_${src}_t${nt}
  log "plan $tag"
  R_LIBS=$HOME/Rlib_joseph dev/agf-chunked/memwatch.sh $R/merge_mem.csv -- \
      Rscript dev/agf-chunked/R/merge/tile_plan_joseph.R data=rds:$T/$src.rds \
      tiles=$nt k=30 out=$E/plan_$src.rds 2>&1 | tail -2
  [ -e $E/plan_$src.rds ] || { log "FAILED plan $tag: cancelled, review later"; return 1; }
  log "merge $tag"
  dev/agf-chunked/memwatch.sh $R/merge_mem.csv -- \
      Rscript dev/agf-chunked/R/merge/bench_merge.R data=rds:$T/$src.rds \
      plan=$E/plan_$src.rds ${ref:+ref=$ref} copies=TRUE overlap=FALSE nt=16 \
      cache=$T/merge_w_$src tag=$tag save_emb=$E/$tag.rds 2>&1 | grep -vE "^\s*$" | tail -40
  [ -e $E/$tag.rds ] || log "FAILED $tag: cancelled, review later"
  rm -rf $T/merge_w_$src
}

one abca4_x123 800
one vhd_x5 800 $T/r2M_emb/r2M_vhd_x5_M1_gram_c1_t16_i4.rds
log "merge done"
touch ~/runs/merge.DONE
