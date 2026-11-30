#!/usr/bin/env bash
# How many iterations / how much oversampling does rsvd need at large F to
# match the exact covariance method? 20k-cell crops of Visium HD and MOSTA.
set -u
cd ~/Banksy
export OPENBLAS_NUM_THREADS=1
R=dev/agf-chunked/results
T=$HOME/tiles
log() { echo "== $* $(date +%T)"; }
for s in vhd_crop_x1 mos_crop_x1; do
  for M in 1 0; do
    for cfg in "8 10" "16 10" "4 40" "8 40" "16 40" "32 40"; do
      set -- $cfg; it=$1; ov=$2
      E=$T/sweep_${s}_M${M}_it${it}_ov${ov}.rds
      log "rsvd $s M=$M n_iter=$it oversample=$ov"
      Rscript dev/agf-chunked/R/bench_scale.R data=rds:$T/$s.rds M=$M method=rsvd group=TRUE \
          num_cores=4 chunk_size=1000 n_iter=$it oversample=$ov tag=sweep_it${it}_ov${ov} \
          save_emb=$E out=$R/ec2v2_sweep_bench.csv 2>&1 | grep -E "total|rror"
      Rscript dev/agf-chunked/R/compare_methods.R tiles=$T/$s.rds a=$E b=$T/v2emb_${s}_M${M}_gram.rds \
          label=${s}_M${M}_rsvd_it${it}_ov${ov}_vs_gram out=$R/ec2v2_sweep_agreement.csv 2>&1 | tail -3
      rm -f $E
    done
  done
done
log "sweep done"
