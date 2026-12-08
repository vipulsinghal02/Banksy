#!/usr/bin/env bash
# Joseph's feat-scaling branch (M = 0) against our chunked gram, on our tiles
# (r8a.4xlarge, 7 Dec 2026). His package: R_LIBS=~/Rlib_joseph. Ours: default.
#   1M: ABCA-4 x7 (in memory) and Xenium x16 (BPCells): his Lanczos ("cpp")
#       and Gram, per copy (group) and as one tissue with spatial_tiles; ours,
#       gram with dense blocks, as one tissue.
#   10M: Xenium x158 (BPCells, past 2^31 nonzeros) as one tissue: his tiled
#       Gram against ours. His grouped Lanczos at 10M is left out: his NEWS
#       reports a 163-189 GB peak, above this machine's 123 GB.
# No retries: a failure is logged ("cancelled, review later") and skipped.
set -u
cd ~/Banksy
unset OPENBLAS_NUM_THREADS
export HDF5_USE_FILE_LOCKING=FALSE
R=dev/agf-chunked/results
T=$HOME/tiles
E=$HOME/tiles/joseph_emb
mkdir -p $E
log() { echo "== $* $(date +%T)"; }

# his: src backend group tiles num_cores workers
his() {
  local src=$1 be=$2 grp=$3 nt=$4 nc=$5 wk=$6
  local tag=j_${src}_${be}_g${grp}_t${nt}
  log "his $tag"
  R_LIBS=$HOME/Rlib_joseph dev/agf-chunked/memwatch.sh $R/joseph_mem.csv -- \
      timeout ${TMO:-0} Rscript dev/agf-chunked/R/bench_joseph.R data=rds:$T/$src.rds backend=$be \
      group=$grp tiles=$nt num_cores=$nc workers=$wk tag=$tag \
      save_emb=$E/$tag.rds out=$R/joseph_bench.csv 2>&1 | grep -E "total|rror|stop" | tail -2
  [ -e $E/$tag.rds ] || log "FAILED $tag: cancelled, review later"
}
# ours: src cores threads chunk (gram, M = 0, one tissue, dense blocks)
ours() {
  local src=$1 nc=$2 nt=$3 cs=$4
  local tag=o_${src}_gram_gFALSE
  log "ours $tag"
  dev/agf-chunked/memwatch.sh $R/joseph_mem.csv -- Rscript dev/agf-chunked/R/bench_scale.R \
      data=rds:$T/$src.rds M=0 method=gram group=FALSE num_cores=$nc num_threads=$nt \
      chunk_size=$cs sparse=FALSE tag=$tag save_emb=$E/$tag.rds \
      out=$R/joseph_ours_bench.csv 2>&1 | grep -E "total|rror" | tail -2
  [ -e $E/$tag.rds ] || log "FAILED $tag: cancelled, review later"
}
cmp() {  # a b label
  [ -e $1 ] && [ -e $2 ] || { log "compare skipped: $3"; return; }
  Rscript -e 'f <- function(a, b, k) { q1 <- qr.Q(qr(a[, 1:k])); q2 <- qr.Q(qr(b[, 1:k]))
      sqrt(max(0, 1 - min(svd(crossprod(q1, q2))$d)^2)) }
    a <- readRDS(commandArgs(TRUE)[1]); b <- readRDS(commandArgs(TRUE)[2])
    cat(commandArgs(TRUE)[3], sapply(c(5, 10, 15, 20), function(k) signif(f(a, b, k), 3)), "\n")' \
    $1 $2 "$3" >> $R/joseph_equality.txt
}

lscpu | grep -E "Model name|^CPU\(s\)"; free -g | head -2
# Scaled down at 3:05 pm PST so everything ends by about 7:30 pm PST (Vipul's
# 9 pm meeting): the 2M rsvd run was skipped (input hidden as vhd_x5.rds.hold,
# restored here); instead rsvd is rerun on the 20k crop with the new C++ code,
# like for like with the crop gram run. Our own 10M one-tissue gram is dropped:
# his 10M run is checked against our saved per-copy embedding (exact copies).
mv $T/vhd_x5.rds.hold $T/vhd_x5.rds 2>/dev/null
log "crop rsvd (new code)"
tag=r2M_vhd_crop_x1_M1_rsvd_c16_t1_i16
dev/agf-chunked/memwatch.sh $R/r2M_mem.csv -- Rscript dev/agf-chunked/R/bench_scale.R \
    data=rds:$T/vhd_crop_x1.rds M=1 method=rsvd group=TRUE num_cores=16 num_threads=1 \
    chunk_size=1000 sparse=FALSE n_iter=16 oversample=40 tag=$tag \
    save_emb=$HOME/tiles/r2M_emb/$tag.rds out=$R/r2M_bench.csv 2>&1 | grep -E "total|rror"
Rscript dev/agf-chunked/R/compare_methods.R tiles=$T/vhd_crop_x1.rds \
    a=$HOME/tiles/r2M_emb/$tag.rds b=$HOME/tiles/r2M_emb/r2M_vhd_crop_x1_M1_gram_c1_t16_i4.rds \
    label=vhd_crop_x1_M1_rsvd_it16_ov40_vs_gram_newcode out=$R/r2M_agreement.csv 2>&1 | tail -3
for src in abca4_x7 xen_x16; do
  nc_ours=1; nt_ours=16; cs=10000
  [ $src = xen_x16 ] && { nc_ours=8; nt_ours=1; cs=2000; }   # BPCells: R path, workers
  his $src cpp TRUE 0 16 1
  his $src gram TRUE 0 16 1
  his $src cpp FALSE 16 16 1
  his $src gram FALSE 16 16 1
  ours $src $nc_ours $nt_ours $cs
  cmp $E/j_${src}_gram_gTRUE_t0.rds $T/emb_${src}_M0_gram.rds "$src his-gram(group) vs ours-gram(group)"
  cmp $E/j_${src}_cpp_gTRUE_t0.rds $T/emb_${src}_M0_gram.rds "$src his-lanczos(group) vs ours-gram(group)"
  cmp $E/j_${src}_gram_gFALSE_t16.rds $E/o_${src}_gram_gFALSE.rds "$src his-gram(tiles) vs ours-gram(one tissue)"
  cmp $E/j_${src}_cpp_gFALSE_t16.rds $E/o_${src}_gram_gFALSE.rds "$src his-lanczos(tiles) vs ours-gram(one tissue)"
done
# 10M, past 2^31, one tissue. Skipped if it would start after 6:45 pm PST.
# Check: the copies are exact and spatially separated, so one-tissue scaling
# equals per-copy scaling and his result should match our saved per-copy run.
if [ $(TZ=America/Los_Angeles date +%H%M) -lt 1845 ]; then
  TMO=75m his xen_x158 gram FALSE 64 16 1   # stopped after 75 min
  cmp $E/j_xen_x158_gram_gFALSE_t64.rds $T/emb_xen_x158_M0_gram.rds "xen_x158 his-gram(tiles, one tissue) vs ours-gram(per copy, saved)"
else
  log "10M skipped: too late to finish before 8 pm PST"
fi
log "joseph done"
