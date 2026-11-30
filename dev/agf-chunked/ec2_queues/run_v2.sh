#!/usr/bin/env bash
# After the sparse-block gate (tmux "gate"): if every gate comparison passed,
# run the decisive comparisons with the new code, then the headless write-up.
#   A. 20k-cell crops of Visium HD (17,213 genes) and MOSTA brain (20,209 genes):
#      every method, and rsvd/lazy vs gram agreement.
#   B. 10M confirmations: rsvd M1 on Visium HD and MOSTA (with the copy check),
#      gram M1 on Xenium (failed with the dense code), gram/rsvd M1 on ABCA-4,
#      (rsvd M0 at 10M dropped at Vipul's request, 28 Nov.)
# No new run starts after the deadline. Retries halve the workers.
set -u
cd ~/Banksy
export OPENBLAS_NUM_THREADS=1 HDF5_USE_FILE_LOCKING=FALSE
R=dev/agf-chunked/results
T=$HOME/tiles
P=ec2v2
MW="dev/agf-chunked/memwatch.sh $R/${P}_mem.csv --"
DEADLINE=$(( $(date +%s) + 30*3600 ))
log() { echo "== $* $(date +%T)"; }
past_deadline() { [ $(date +%s) -ge $DEADLINE ]; }

while tmux has-session -t gate 2>/dev/null; do sleep 30; done
log "gate finished"
cat $R/ec2v2_gate_compare.csv
# Pass: every run's top 10 PCs and singular values match the dense code; for
# gram (exact) all 20 PCs must match. The rsvd tail (PCs 15-20, unconverged)
# may amplify rounding differences, so it is only required to stay close.
ok=$(Rscript -e 'x <- read.csv("dev/agf-chunked/results/ec2v2_gate_compare.csv"); g <- grepl("_gram_", x$label); cat(nrow(x) == 24 && all(x$sin10 <= 1e-6) && all(x$sv_rel[g] <= 1e-8) && all(x$sin_all[g] <= 1e-6) && all(x$sin_all <= 1e-2))')
if [ "$ok" != "TRUE" ]; then
  log "GATE FAILED: not running the new-code benchmarks"
  echo "Gate failed at $(date). See ~/runs/gate.log and $R/ec2v2_gate_compare.csv. No benchmarks were run with the new code." > ~/runs/FINISHED_v2.md
  exit 1
fi
log "gate passed"

VHD=rds:$HOME/data/visiumhd_mbrain/visiumhd_mbrain_008um.rds
MOS=rds:$HOME/data/mosta/mosta_e165_brain.rds
mk() {  # name source copies backend
  [ -e $T/$1.rds ] && return 0
  log "make_tiles $1"
  /usr/bin/time -v Rscript dev/agf-chunked/R/make_tiles.R data=$2 copies=$3 layout=separate noise=none \
      backend=$4 out=$T/$1 2>&1 | grep -E "Elapsed|Maximum resident|rror" || true
  [ -e $T/$1.rds ] || log "make_tiles FAILED $1"
}
done_already() { grep -q "tiles/$1.rds\",.*,$2,\"$3\"" $R/${P}_bench.csv 2>/dev/null; }
run() {  # src M method num_cores chunk check(0/1) [blas threads]
  local src=$1 M=$2 m=$3 nc=$4 cs=$5 chk=$6 bt=${7:-1}
  local D=rds:$T/$src.rds E=$T/v2emb_${src}_M${M}_${m}.rds
  if done_already $src $M $m; then log "skip $src M=$M $m (done)"; return; fi
  if past_deadline; then log "deadline: not starting $src M=$M $m"; return; fi
  local ok=0
  for attempt in 1 2 3; do
    log "bench $src M=$M $m cores=$nc chunk=$cs blas=$bt (attempt $attempt)"
    if OPENBLAS_NUM_THREADS=$bt $MW Rscript dev/agf-chunked/R/bench_scale.R data=$D M=$M method=$m group=TRUE \
        num_cores=$nc chunk_size=$cs tag=v2_$src save_emb=$E out=$R/${P}_bench.csv 2>&1 | grep -E "total|sparse rows|rror"; then
      done_already $src $M $m && { ok=1; break; }
    fi
    log "bench FAILED $src M=$M $m cores=$nc"
    [ $nc -le 1 ] && break
    nc=$(( nc / 2 )); [ $nc -lt 1 ] && nc=1
  done
  [ $ok = 1 ] || { rm -f $E; return; }
  if [ $chk = 1 ]; then
    log "check $src M=$M $m"
    Rscript dev/agf-chunked/R/check_copies.R data=$D M=$M method=$m group=TRUE emb=$E \
        ref_cores=8 chunk_size=$cs tag=v2_$src out=$R/${P}_copies.csv 2>&1 | tail -3
  fi
}
cmp() {  # src a b label
  [ -e $T/v2emb_$1_$2.rds ] && [ -e $T/v2emb_$1_$3.rds ] || { log "cmp skipped $4"; return; }
  log "compare $4"
  Rscript dev/agf-chunked/R/compare_methods.R tiles=$T/$1.rds a=$T/v2emb_$1_$2.rds b=$T/v2emb_$1_$3.rds \
      label=$4 out=$R/${P}_method_agreement.csv 2>&1 | tail -4
}

# ---- A. crops
mk vhd_crop_x1 rds:$HOME/data/visiumhd_mbrain/visiumhd_mbrain_008um_crop20k.rds 1 dgc
mk mos_crop_x1 rds:$HOME/data/mosta/mosta_e165_brain_crop20k.rds 1 dgc
for s in vhd_crop_x1 mos_crop_x1; do
  run $s 0 lazy 16 0 0
  run $s 0 rsvd 8 1000 0
  run $s 1 rsvd 8 1000 0
  run $s 0 gram 1 500 0 16
  run $s 1 gram 1 500 0 16
  cmp $s M0_rsvd M0_gram ${s}_M0_rsvd_vs_gram
  cmp $s M1_rsvd M1_gram ${s}_M1_rsvd_vs_gram
  cmp $s M0_lazy M0_gram ${s}_M0_lazy_vs_gram
done

# ---- B. 10M confirmations
mk vhd_x25 $VHD 25 bpcells
run vhd_x25 1 rsvd 8 1000 1
mk mos_x153 $MOS 153 bpcells
run mos_x153 1 rsvd 8 1000 1
run xen_x158 1 gram 8 2000 1
run abca4_x62 1 gram 10 10000 0
run abca4_x62 1 rsvd 10 10000 0
rm -f $T/v2emb_*_x25_* $T/v2emb_*_x153_* $T/v2emb_*_x62_* $T/v2emb_*_x158_*
log "v2 done"

while pgrep -f "claude --resume" >/dev/null; do sleep 60; done
log "headless write-up"
cd ~ && claude --resume 87ed3d7d-8eb2-49a7-9bf2-3a50f9eeca1c --fork-session --permission-mode auto \
   -p "$(cat ~/runs/v2_prompt.md)" > ~/runs/v2_claude.log 2>&1
log "headless session exited ($?)"
