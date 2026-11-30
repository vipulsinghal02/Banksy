#!/usr/bin/env bash
# run_v4b.sh: run_v4.sh plus the HVG test (A2); restarted 29 Nov 2026.
# Accuracy-matched rsvd at 10M cells (Vipul, 29 Nov 2026). Replaces run_v3.sh,
# which would have rerun Visium HD 10M at the inaccurate defaults.
#   A. Calibration at ~1M cells (ABCA-4 x7, Xenium x16, M = 1): rsvd with
#      oversample 40 and n_iter 8, 16 against the exact gram embeddings. Pick
#      per dataset the smallest n_iter with top-20 sin <= 0.03 and kNN Jaccard
#      >= 0.97; if neither passes, use 32. Visium HD and MOSTA use 16 (from the
#      sweep on their crops: top-20 sin 0.007-0.025, Jaccard 0.976-0.986).
#   B. 10M, M = 1, oversample 40, chosen n_iter, cheapest first: ABCA-4,
#      Xenium, Visium HD (also confirms the overflow fix), MOSTA. Copy check
#      for each; for ABCA-4 and Xenium also agreement with the 10M gram run.
# Retry rule (personal_notes/knowledge/cross_cutting/failed-runs-cancel-dont-retry.md):
# only after an out-of-memory kill (exit 137), at most 2 retries with half the
# workers, and only while the time spent since the first failure is under one
# normal run of the job. Anything else: log, cancel, next run.
# A placeholder process whose command line contains "claude --resume" makes
# run_v2.sh's write-up and the watchdog wait until this queue is done.
set -u
cd ~/Banksy
export OPENBLAS_NUM_THREADS=1 HDF5_USE_FILE_LOCKING=FALSE R_LIBS=$HOME/Rlib_fix
R=dev/agf-chunked/results
T=$HOME/tiles
P=ec2v4
OV=40
log() { echo "== $* $(date +%T)"; }
bash -c 'exec -a "claude --resume HOLD-for-run_v4b" sleep infinity' &
HOLD=$!
until grep -q "== v2 done" ~/runs/v2.log; do sleep 30; done
log "v2 benchmarks done; starting accuracy-matched rsvd"
DEADLINE=$(( $(date +%s) + 60*3600 ))   # no new 10M run starts after this

ok_row() { grep -q "tiles/$1.rds\",.*,1,\"rsvd\",$2,$OV," $R/${P}_bench.csv 2>/dev/null; }

# bench src n_iter cores chunk expected_min [check 0/1] [gram_ref]
bench() {
  local src=$1 it=$2 nc=$3 cs=$4 exp_min=$5 chk=${6:-0} ref=${7:-}
  local E=$T/v4emb_${src}_M1_rsvd_it${it}.rds first_fail=0 ok=0
  if [ $(date +%s) -ge $DEADLINE ]; then log "deadline: not starting $src n_iter=$it"; return; fi
  for attempt in 1 2 3; do
    log "bench $src M=1 rsvd n_iter=$it oversample=$OV cores=$nc chunk=$cs (attempt $attempt)"
    dev/agf-chunked/memwatch.sh $R/${P}_mem.csv -- Rscript dev/agf-chunked/R/bench_scale.R \
        data=rds:$T/$src.rds M=1 method=rsvd group=TRUE num_cores=$nc chunk_size=$cs \
        n_iter=$it oversample=$OV tag=v4_${src}_it${it} save_emb=$E out=$R/${P}_bench.csv 2>&1 \
        | grep -E "total|sparse rows|rror"
    ok_row $src $it && { ok=1; break; }
    if ! tail -1 $R/${P}_mem.csv | grep -q ",137,"; then
      log "FAILED (not out of memory) $src n_iter=$it: cancelled, review later"; break
    fi
    [ $first_fail = 0 ] && first_fail=$(date +%s)
    if [ $(( ($(date +%s) - first_fail) / 60 )) -ge $exp_min ] || [ $attempt = 3 ]; then
      log "OOM, retry budget used $src n_iter=$it: cancelled, review later"; break
    fi
    pkill -f "bench_scale.R" ; sleep 30
    nc=$(( nc / 2 )); [ $nc -lt 1 ] && nc=1
    log "out of memory: retrying with $nc workers"
  done
  [ $ok = 1 ] || { rm -f $E; return 1; }
  if [ $chk = 1 ]; then
    log "check $src n_iter=$it"
    Rscript dev/agf-chunked/R/check_copies.R data=rds:$T/$src.rds M=1 method=rsvd group=TRUE \
        n_iter=$it oversample=$OV emb=$E ref_cores=8 chunk_size=$cs tag=v4_${src}_it${it} \
        out=$R/${P}_copies.csv 2>&1 | tail -3
  fi
  if [ -n "$ref" ] && [ -e "$ref" ]; then
    log "compare $src n_iter=$it vs gram"
    Rscript dev/agf-chunked/R/compare_methods.R tiles=$T/$src.rds a=$E b=$ref \
        label=${src}_M1_rsvd_it${it}_ov${OV}_vs_gram out=$R/${P}_agreement.csv 2>&1 | tail -3
  fi
  return 0
}

# smallest n_iter in {8,16} meeting the bar on this label prefix, else 32
choose() {
  Rscript -e '
    x <- read.csv("dev/agf-chunked/results/ec2v4_agreement.csv")
    x <- x[startsWith(x$label, commandArgs(TRUE)[1]) & x$k == 20, ]
    for (it in c(8, 16)) {
      r <- x[grepl(paste0("_it", it, "_"), x$label), ]
      if (nrow(r) && r$sin_k[1] <= 0.03 && r$jaccard[1] >= 0.97) { cat(it); quit() }
    }
    cat(32)' "$1" 2>/dev/null || echo 32
}

# ---- A. calibration at ~1M
for it in 8 16; do
  bench abca4_x7 $it 8 10000 30 0 $T/emb_abca4_x7_M1_gram.rds
  bench xen_x16 $it 8 2000 60 0 $T/emb_xen_x16_M1_gram.rds
done
IT_ABCA=$(choose abca4_x7_M1); IT_XEN=$(choose xen_x16_M1)
log "chosen n_iter: ABCA-4 $IT_ABCA, Xenium $IT_XEN, Visium HD 16, MOSTA 16"
rm -f $T/v4emb_abca4_x7_* $T/v4emb_xen_x16_*

# ---- A2. HVG test (Vipul, 2:40 pm PST 29 Nov): the 20k-cell crops of Visium HD
# and MOSTA reduced to 2,000 and 5,000 HVGs; M = 1; gram (exact) against rsvd at
# the defaults (4, 10) and at (8, 40), (16, 40). No retries: these take minutes.
for s in vhd_crop_x1 mos_crop_x1; do
  for n in 2000 5000; do
    h=${s}_hvg$n
    [ -e $T/$h.rds ] || Rscript ~/runs/hvg_subset.R $T/$s.rds $n $T/$h.rds
    G=$T/v4emb_${h}_M1_gram.rds
    log "hvg gram $h"
    OPENBLAS_NUM_THREADS=16 dev/agf-chunked/memwatch.sh $R/${P}_hvg_mem.csv -- Rscript dev/agf-chunked/R/bench_scale.R \
        data=rds:$T/$h.rds M=1 method=gram group=TRUE num_cores=1 chunk_size=500 \
        tag=v4hvg_$h save_emb=$G out=$R/${P}_hvg_bench.csv 2>&1 | grep -E "total|rror"
    [ -e $G ] || { log "hvg gram FAILED $h: cancelled, review later"; continue; }
    for cfg in "4 10" "8 40" "16 40"; do
      set -- $cfg; it=$1; ov=$2
      E=$T/v4emb_${h}_M1_rsvd_it${it}_ov${ov}.rds
      log "hvg rsvd $h n_iter=$it oversample=$ov"
      dev/agf-chunked/memwatch.sh $R/${P}_hvg_mem.csv -- Rscript dev/agf-chunked/R/bench_scale.R \
          data=rds:$T/$h.rds M=1 method=rsvd group=TRUE num_cores=8 chunk_size=1000 \
          n_iter=$it oversample=$ov tag=v4hvg_${h}_it${it}_ov${ov} save_emb=$E \
          out=$R/${P}_hvg_bench.csv 2>&1 | grep -E "total|rror"
      [ -e $E ] || { log "hvg rsvd FAILED $h n_iter=$it: cancelled, review later"; continue; }
      Rscript dev/agf-chunked/R/compare_methods.R tiles=$T/$h.rds a=$E b=$G \
          label=${h}_M1_rsvd_it${it}_ov${ov}_vs_gram out=$R/${P}_hvg_agreement.csv 2>&1 | tail -3
      rm -f $E
    done
    rm -f $G
  done
done
log "hvg test done"

# ---- B. 10M, cheapest first
bench abca4_x62 $IT_ABCA 10 10000 150 1 $T/keep_abca4_x62_M1_gram.rds
bench xen_x158 $IT_XEN 10 2000 700 1 $T/keep_xen_x158_M1_gram.rds
bench vhd_x25 16 8 1000 600 1
bench mos_x153 16 8 1000 700 1
rm -f $T/v4emb_*_x62_* $T/v4emb_*_x158_* $T/v4emb_*_x25_* $T/v4emb_*_x153_*
log "v4 done"
kill $HOLD
