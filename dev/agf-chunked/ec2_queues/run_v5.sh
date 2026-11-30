#!/usr/bin/env bash
# Fair gram timings (30 Nov 2026). The gate showed that on Xenium the gram
# method with sparse blocks (sparse = auto, the default) is 3.5x slower than
# with dense blocks (1M cells: 1,164 s against 332 s), yet every new-code gram
# run since then (crops, HVG crops, Xenium 10M) used auto. Rerun them with
# sparse = FALSE, after run_v4b.sh. Timings only, plus a sanity comparison
# against the auto embeddings (both exact: must agree to rounding).
# Retry rule: only after an out-of-memory kill, once, with half the workers.
set -u
cd ~/Banksy
export HDF5_USE_FILE_LOCKING=FALSE R_LIBS=$HOME/Rlib_fix
R=dev/agf-chunked/results
T=$HOME/tiles
P=ec2v5
log() { echo "== $* $(date +%T)"; }
bash -c 'exec -a "claude --resume HOLD-for-run_v5" sleep infinity' &
HOLD=$!
until grep -q "== v4 done" ~/runs/v4.log; do sleep 30; done
log "v4 done; starting dense-block gram reruns"

# g src M cores chunk blas [ref_emb]
g() {
  local src=$1 M=$2 nc=$3 cs=$4 bt=$5 ref=${6:-}
  local E=$T/v5emb_${src}_M${M}_gram.rds
  for attempt in 1 2; do
    log "gram sparse=FALSE $src M=$M cores=$nc blas=$bt (attempt $attempt)"
    OPENBLAS_NUM_THREADS=$bt dev/agf-chunked/memwatch.sh $R/${P}_mem.csv -- Rscript dev/agf-chunked/R/bench_scale.R \
        data=rds:$T/$src.rds M=$M method=gram group=TRUE num_cores=$nc chunk_size=$cs sparse=FALSE \
        tag=v5_${src}_c${nc}_b${bt} save_emb=$E out=$R/${P}_bench.csv 2>&1 | grep -E "total|rror"
    [ -e $E ] && break
    tail -1 $R/${P}_mem.csv | grep -q ",137," || { log "FAILED (not out of memory) $src M=$M: cancelled, review later"; return; }
    [ $attempt = 2 ] && { log "OOM twice $src M=$M: cancelled, review later"; return; }
    pkill -f "bench_scale.R data=rds:$T/$src.rds"; sleep 30
    nc=$(( nc / 2 )); [ $nc -lt 1 ] && nc=1
  done
  if [ -n "$ref" ] && [ -e "$ref" ]; then
    Rscript dev/agf-chunked/R/compare_methods.R tiles=$T/$src.rds a=$E b=$ref \
        label=${src}_M${M}_gram_dense_vs_auto out=$R/${P}_agreement.csv 2>&1 | tail -2
  fi
  rm -f $E
}

# crops and HVG crops: one process, 16 BLAS threads (as the auto runs)
for s in vhd_crop_x1 mos_crop_x1; do
  g $s 1 1 500 16 $T/v2emb_${s}_M1_gram.rds
  g $s 0 1 500 16 $T/v2emb_${s}_M0_gram.rds
  g ${s}_hvg2000 1 1 500 16
  g ${s}_hvg5000 1 1 500 16
done
# Xenium 1M: the worker/BLAS split (8 x 1 as rsvd's calibration; 4 x 4)
g xen_x16 1 8 2000 1
g xen_x16 1 4 2000 4
# Xenium 10M, as the auto run (8 workers, 1 BLAS thread)
g xen_x158 1 8 2000 1 $T/keep_xen_x158_M1_gram.rds
log "v5 done"
kill $HOLD
