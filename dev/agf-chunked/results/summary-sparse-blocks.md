# The sparse-block chunk builder: speed, accuracy at equal settings, and the default method

Dates: 29–30 November 2026 (US Pacific). Machine: one r8a.4xlarge (16 cores,
123 GB). Code: commit `029d5ea` (sparse own/neighbour-mean blocks, in-place
accumulation, no full GC in workers, orphan guard, neighbour search on all
cores) and `1dcd749` (overflow fix in the statistics merge). The dense-builder
ladder that this replaces is in `summary-ec2-ladder.md`.

Data: `ec2v2_gate_*.csv` (1M gate), `ec2v2_*.csv` (crops, first 10M runs),
`ec2v2_sweep_*.csv` (rsvd settings sweep), `ec2v4_*.csv` (accuracy-matched
rsvd at 1M and 10M), `ec2v4_hvg_*.csv` (HVG test), `ec2v5_*.csv` (gram with
dense blocks). Figures: `figs_v2/`.

Terms. **gram**: accumulate Z Zᵀ over chunks and take its eigenvectors; exact.
**rsvd**: randomized subspace iteration over the chunks, with `n_iter`
iterations and `oversample` extra directions; approximate. **lazy**: Joseph's
sparse operator with irlba (no AGF only). **sin θ₂₀**: sine of the largest
principal angle between two sets of 20 PCs (0 = identical). **overlap**: mean
Jaccard index of each cell's 20 nearest neighbours in the two embeddings.
"Accuracy-matched" rsvd means settings that agree with gram to sin θ₂₀ ≤ 0.03
and overlap ≥ 0.97. M = 1 means with the AGF.

## Headlines

- **rsvd at its defaults (n_iter 4, oversample 10) is not accurate enough**,
  and all rsvd results below are at accuracy-matched settings unless marked.
  The number of iterations needed depends on the data:
  - imaging panels (ABCA-4 MERFISH, Xenium 5K): **8 iterations, oversample
    40** (sin θ₂₀ ≤ 1.1e-5, overlap ≥ 0.99997, at 1M and at 10M);
  - sequencing-based whole transcriptome (Visium HD, Stereo-seq MOSTA):
    **16** (overlap 0.976–0.986) or 32 (overlap ≥ 0.9996);
  - the same after selecting 2,000–5,000 HVGs: **not reached even at 16**
    (overlap 0.31 on Visium HD, 0.78–0.90 on MOSTA).
- **gram should use dense blocks.** The sparse block makes gram 3.5× slower
  on Xenium (1,164 s against 332 s at 1M) and does not help it on ABCA-4. It
  speeds rsvd by 10–20%. Recommend `sparse = FALSE` for gram; keep
  `sparse_max_density = 0.15` for rsvd.
- **At ten million cells with the AGF, at equal accuracy:**

  | data | genes | gram (exact) | rsvd, matched | ratio |
  |---|---|---|---|---|
  | ABCA-4 | 1,122 | **15.7 min**, 10 workers | 37.8 min, 10 workers, 8 iterations | gram 2.4× faster |
  | Xenium | 5,000 | **83.3 min**, 8 workers | 111 min, 10 workers, 8 iterations | gram 1.3× faster, 1.7× fewer worker-hours |
  | Visium HD | 17,213 | not run | 8.1 h, 8 workers, 16 iterations | – |
  | MOSTA | 20,209 | not run | 9.1 h, 8 workers, 16 iterations | – |

  All copy checks passed (worst sin θ 4.9e-8).
- **The rsvd/gram crossover lies between 15,000 and about 50,000 features**,
  and only on data where rsvd converges. Below it (every imaging panel, and
  every HVG-selected dataset) gram is faster and exact. On the
  whole-transcriptome crops (52–61k features) matched rsvd used 2.5–4.5× fewer
  core-seconds than gram, and 10–16× less memory in the main process. The old predictions
  (about 6,000 genes; 400–1,000 with sparse blocks) assumed rsvd at its
  inaccurate defaults and are withdrawn.
- **Recommended package default: gram, with dense blocks.** rsvd only for
  whole-transcriptome inputs with the AGF and no gene selection (F above
  roughly 30,000), with `n_iter ≥ 16, oversample = 40`, after checking the
  iteration count against gram on a subset. Its defaults should change.
- **Sizing (with the AGF, expression on disk):** about 22M cells on 123 GB,
  46M on 256 GB, 92M on 512 GB, limited by the main process's build peak of
  about 5 GB per million cells.
- **Failures:** Visium HD 10M failed three times with NaN in QR (integer
  overflow in `.agfStatsMerge`, fixed in `1dcd749`); about 8 h were lost to
  retries of a deterministic error. Every later run succeeded.

## Details

### 1. Speed against the old builder at about 1M cells

Seconds, 16 workers, rsvd at its defaults (this section compares builders,
not methods). Old = dense builder after the GC fix (`ec2big_refit/fix`),
which ran at various worker counts; `figs_v2/gate_old_vs_new.png` compares
core-minutes per million cells.

| data | M | method | new, auto | new, sparse = TRUE | new, sparse = FALSE | old |
|---|---|---|---|---|---|---|
| ABCA-4 | 1 | gram | 73 | 173 | **69** | 75 (16 w) |
| ABCA-4 | 1 | rsvd | **96** | 104 | 110 | 121 (16 w) |
| ABCA-4 | 0 | gram | **35** | 102 | **35** | – |
| ABCA-4 | 0 | rsvd | **45** | 56 | 58 | 70 (16 w) |
| Xenium | 1 | gram | 1,164 | 4,144 | **332** | old OOM at 10M; 1,898 (3 w, pilot) |
| Xenium | 1 | rsvd | **302** | 342 | 335 | 565 (8 w) |
| Xenium | 0 | gram | 666 | 2,724 | **173** | 333 (8 w) |
| Xenium | 0 | rsvd | **188** | 239 | 223 | – |

The gate also checked that every new run reproduces the old embedding:
sin θ₁₀ ≤ 7.6e-8 in all 24 combinations; gram's 20 PCs and singular values
to 1e-6 and 1e-8.

*Why the sparse block hurts gram.* The block of Z Zᵀ that couples the sparse
rows with the dense AGF rows (`agf_gram_cross_lower`) is accumulated one
non-zero at a time, writing a whole column of G for each. It is bound by
memory bandwidth, whereas the dense path is a single BLAS `dsyrk` per chunk.
Fix: dense blocks for gram (or a dense GEMM for the cross block).

### 2. The choice of `sparse_max_density`

`auto` treats the own-expression rows as sparse when their density is below
0.15, and the neighbour-mean rows (H0) too when they are. On ABCA-4 and
Xenium `auto` chose the own rows only (H0 was denser than 0.15); on the
Visium HD crop it chose both (34,426 rows), on MOSTA the own rows only.
Forcing H0 sparse (`TRUE`) made rsvd 8–27% slower than `auto` on ABCA-4 and
Xenium, so the threshold is not too high. No run tested a higher threshold
on data where H0 lies between 0.15 and 0.3, so the data do not support a
change. **Keep 0.15 for rsvd. For gram, switch the sparse block off.**

### 3. The 20k-cell whole-transcriptome crops

Visium HD mouse brain, 8 µm bins (17,213 genes, F = 51,639 with the AGF);
MOSTA E16.5 brain, cell bins (20,209 genes, F = 60,627). gram with dense
blocks ran as one process with 16 BLAS threads (it holds one F × F matrix,
21–29 GB). rsvd ran with 4 workers.

| crop | M | gram (dense blocks) | rsvd 16, 40 | rsvd 32, 40 | gram main GB | rsvd main GB |
|---|---|---|---|---|---|---|
| Visium HD | 1 | 203 s | 219 s (sin θ₂₀ 0.017) | 398 s (0.0002) | 24.8 | 1.8 |
| Visium HD | 0 | 82 s | 76 s (0.0066) | 137 s | 12.2 | 1.2 |
| MOSTA | 1 | 261 s | 322 s (0.025) | 600 s (0.0005) | 33.0 | 2.1 |
| MOSTA | 0 | 103 s | 158 s (0.025) | 273 s | 16.1 | 1.4 |

Per 1,000 cells, in core-minutes (wall time × cores used): gram 1.1–3.5;
rsvd 16, 40: 0.25–1.07. Taken that way rsvd is 2.6–4.3× cheaper; in wall time
on this machine the two are about equal, because rsvd used 4 of the 16
cores. gram fitted on the crops (33 GB peak) but at 10M it would hold
21–29 GB per worker, so only 2–3 workers fit on 123 GB.

The lazy operator (no AGF) matched gram: overlap 0.9991 (Visium HD) and 0.999
(MOSTA), sin θ₁₀ ≤ 2.6e-8.

rsvd at the defaults against gram on the crops (M = 1): sin θ₁₀ 0.17–0.95,
sin θ₂₀ 0.83–1.0, overlap 0.24–0.48, captured variance 2–3% short.

The full sweep (`ec2v2_sweep_*.csv`, `figs_v2/sweep_cost_accuracy.png`):
raising `oversample` alone does little; the iterations decide. This is the
behaviour of subspace iteration, whose error in direction i falls like
(σ_{ℓ+1}/σ_i)^{2(q+1)}: on a flat spectrum only the exponent helps. Time is
proportional to the passes (n_iter + 2 or + 3): 16 iterations cost about 3×
the default, 32 about 5.7×. Memory does not change.

### 4. After selection of variable genes

The two crops reduced to their 2,000 or 5,000 most variable genes
(`~/runs/hvg_subset.R`: variance of the log-normalised expression), M = 1.
gram with dense blocks (1 process, 16 threads) against rsvd (8 workers):

| crop | gram | rsvd 4, 10 | rsvd 8, 40 | rsvd 16, 40 | overlap at 16, 40 |
|---|---|---|---|---|---|
| Visium HD, 2k | **16.5 s** | 14.7 s | 20.1 s | 31.9 s | 0.31 |
| Visium HD, 5k | **34.6 s** | 25.2 s | 47.1 s | 80.2 s | 0.31 |
| MOSTA, 2k | **13.3 s** | 15.1 s | 14.2 s | 26.2 s | 0.78 |
| MOSTA, 5k | **38.3 s** | 22.5 s | 36.4 s | 59.6 s | 0.90 |

**Does rsvd have any advantage after HVG selection? No.** gram is 1.6–2.3×
faster than rsvd at 16 iterations, uses less memory in total (3.5 GB in one
process against about 11 GB in eight), and is exact; rsvd has not converged
at 16 iterations. Selection gives every gene unit variance, which presumably
flattens the spectrum. Caveat: for F > 3,000 gram's eigenvectors come from
irlba on the F × F matrix, and these crops have no independent exact
reference; but rsvd approaches gram monotonically as n_iter grows (Visium HD
2k, sin θ₅: 0.36 → 0.032 → 0.0014). Figure: `figs_v2/hvg_test.png`.

### 5. Ten million cells

*rsvd at accuracy-matched settings* (`ec2v4_*`; calibration at 1M chose 8
iterations for ABCA-4 and Xenium; 16 for Visium HD and MOSTA from the crop
sweep):

| data | cells | n_iter | workers | time | main GB | total GB | copy check |
|---|---|---|---|---|---|---|---|
| ABCA-4 | 10.1M | 8 | 10 | 37.8 min | 61.4 | 92.7 | pass (4.5e-8) |
| Xenium | 10.0M | 8 | 10 | 111.0 min | 50.6 | 99.3 | pass (3.3e-8) |
| Visium HD | 9.8M | 16 | 8 | 8.10 h | 47.4 | 76.9 | pass (4.9e-8) |
| MOSTA | 10.0M | 16 | 8 | 9.12 h | 48.7 | 84.8 | pass (3.9e-8) |

Against the 10M gram runs: ABCA-4 sin θ₂₀ 1.1e-5, overlap 0.99997; Xenium
4.9e-6, overlap 1.0.

*gram:* ABCA-4 15.7 min (10 workers, sparse auto, which on ABCA-4 equals
dense within 6%); Xenium 83.3 min with dense blocks (8 workers, total 97 GB;
the earlier run with sparse auto took 236.9 min and agrees with it to
sin θ₂₀ 3e-8). Xenium 1M, dense blocks: 8 workers × 1 thread 509 s, 4 × 4
563 s, so the worker/thread split matters little.

For Visium HD and MOSTA gram was not run at 10M; with 21–29 GB per worker it
would run on 2–3 workers here. Their rsvd accuracy rests on the crop sweep
and the copy check.

*Defaults: approximate, shown only for cost reference.* rsvd at n_iter 4,
oversample 10: ABCA-4 10M 24.9 min; MOSTA 10M 3.27 h (both passed the copy
check, which does not test accuracy).

Figure: `figs_v2/matched_10M.png`.

### 6. The crossover and the default method

- Old prediction (dense builder, from work counts with rsvd at its
  defaults): equal cost near F ≈ 19,000 (about 6,000 genes with the AGF).
  With sparse blocks the prediction fell to 400–1,000 genes. Both compared
  an approximate method with an exact one and are withdrawn.
- Measured at equal accuracy: gram is faster at F = 3,366 (2.4×) and
  F = 15,000 (1.3× in wall time, 1.7× in worker-hours); rsvd is cheaper in
  core-time at F = 52,000–61,000 when the spectrum lets it converge (2.6–4.3×
  on the crops) and needs 10–16× less memory in the main process. The crossover lies
  between, not located more exactly.
- After HVG selection (F = 6,000–15,000 with the AGF) gram wins outright.

**Recommendation:** gram with dense blocks as the default. rsvd, with
`n_iter ≥ 16, oversample = 40`, for whole-transcriptome inputs with the AGF
(F ≳ 30,000) where gram's F × F matrix limits the workers; its iteration
count should be checked against gram on a subset of the cells. The present
rsvd defaults should be raised, or the method should estimate its own error.

### 7. Sizing

Fitted from the 10M runs with the new builder and the 20M ladder runs.

Assumptions:
- with the AGF, expression on disk: build peak of the main process
  b = 5.0 GB per million cells (measured 4.8–5.1 at 10M on Xenium, Visium HD
  and MOSTA; 4.7–4.8 at 20M on ABCA-4); +1.1 GB per million when the
  expression is in memory (ABCA-4 10M: 6.1);
- during the passes the main process holds 58% of b (probe at 1M);
- per worker (measured at 10M, total minus pass-time main, divided by
  workers): 5–7 GB for rsvd, 5–8.5 GB for gram on imaging panels; for gram on
  whole-transcriptome panels add 8F² bytes (21–29 GB), so 27–35 GB;
- 10% headroom. Without the AGF the build peak is 1.5–3 GB per million, so
  the limits are 2–3 times larger.

| machine | largest n with the AGF | workers at that n: imaging panels | rsvd, whole transcriptome | gram, whole transcriptome | workers at 10M: imaging / gram whole transcriptome |
|---|---|---|---|---|---|
| 123 GB | 22M | 5–6 | 6 | 1 | 9–11 / 2–3 |
| 256 GB | 46M | 11–13 | 13–16 | 2–3 | 23+ / 5–7 |
| 512 GB | 92M | 22–27 | 27–32 | 5–7 | 50+ / 12–16 |

Worker counts above the machine's cores give no further speed. Time scales
about linearly in n and inversely in workers: at 10M, accuracy-matched rsvd
costs about 6 worker-hours (ABCA-4), 18.5 (Xenium), 65 (Visium HD) and 73
(MOSTA); gram 2.6 (ABCA-4) and 11 (Xenium).

The lazy operator (no AGF) needs about 5.1 GB per million cells in the main
process (20M ABCA-4: 101.5 GB) and is limited by the Matrix package's
2³¹ − 1 non-zeros: about 3M cells on Xenium. Holding the expression as
column blocks would remove that limit (not yet done).

### 8. Failures and retries

- **Visium HD 10M, rsvd (defaults), 28–29 November:** three failures with
  `Error in qr.default(Y): NA/NaN/Inf` at 8, 4 and 2 workers (69 min, 2.2 h,
  4.6 h; about 8 h of machine time). Cause: in `.agfStatsMerge`,
  `a$n * b$n` for groups of 393,543 cells exceeded R's 32-bit integers; `m2`
  became NA and the scaling NaN. Fixed by counting in doubles (`1dcd749`,
  with a test). The bug predates the sparse blocks. The queue's retry rule
  halved the workers on every failure, though this one was deterministic.
- That rerun at the defaults (`run_v3.sh`) was cancelled before it started,
  because default-setting rsvd is not wanted. The accuracy-matched rerun
  (`run_v4b.sh`, fixed library) succeeded at the first attempt.
- No run of `run_v4b.sh` or `run_v5.sh` failed or was retried. Both queues
  followed the revised rule (retry only an out-of-memory kill, at most
  twice, within one normal run's time).
- The gram timings first taken with sparse `auto` (crops, HVG crops, Xenium
  10M) overstated gram's cost by 2.1–4.3×; they were repeated with dense
  blocks (`run_v5.sh`), and the dense and sparse embeddings agree to
  sin θ₂₀ ≤ 5e-8.

### 9. Later

- Make `sparse = FALSE` the default for gram, or compute the cross block
  with a dense GEMM.
- Raise rsvd's defaults, or add an error estimate.
- Blocked lazy operator (column blocks of dgCMatrix) to lift the 2³¹ limit.
- Check whether λ can be changed by rescaling an unweighted G.
- Reduce the build peak of the neighbour weight matrices.
