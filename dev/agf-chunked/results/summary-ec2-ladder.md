# EC2 scale ladder with the dense chunk builder (baseline)

Dates: 28–29 November 2026 (US Pacific). Machine: one r8a.4xlarge (16 cores,
123 GB usable memory, no swap). Branch `feat-agf-rsvd`, code at commit
`344ab7d` (dense chunk builder, garbage collection per chunk, parallel
neighbour search). Data: `ec2big_ladder_{bench,mem,copies}.csv`; figures in
`figs/`. This ladder is the **baseline**; the sparse-block builder that
replaced it is in `summary-sparse-blocks.md`.

**Read this first.** Every "rsvd" run in this ladder used the defaults
`n_iter = 4, oversample = 10`, which are **approximate** (on these panels the
first 10 components agree with gram to sin θ ≤ 2.5e-3, but all 20 only to
0.10–0.13; kNN overlap 0.91–0.95). The rsvd times below are therefore shown
only as cost references. At equal accuracy rsvd needs about 8 iterations and
oversample 40 on these panels, which costs about 1.6× the default time (11
passes instead of 7). gram is exact.

## Headlines

- **Correctness holds at every size.** Every chunked run, at 5, 10 and 20
  million cells, on ABCA-4 (MERFISH, 1,122 genes) and Xenium Prime 5K (5,000
  genes), with and without the AGF, passed the exact-copy check: worst sin θ
  over all 20 PCs and all copies 4.7e-8, kNN overlap 1.0.
- **20 million cells with the AGF fit on 123 GB, only just.** ABCA-4 at 20M,
  M = 1, 6 workers: gram 82.8 min, peak 118 GB; rsvd (defaults) 171 min, peak
  124 GB.
- **gram was the cheaper method on these panels, and is exact.** With the
  AGF at 10M on ABCA-4: gram 19.3 min on 9 workers against rsvd (defaults)
  34.2 min on 10.
- **The main process sets the limit.** Its peak, reached while the neighbour
  weight matrices are built, is about 6 GB per million cells with the AGF
  (expression in memory) or 4.8 GB (on disk), and about 1.5–3 GB without.
- **Four out-of-memory kills, all explained:** three of gram without the AGF
  at 10M ABCA-4 (copy-on-write of the main process's heap in the workers, then
  orphaned workers) and one of gram with the AGF at 10M Xenium on 4 workers
  (the same mechanism; F = 15,000). The sparse-block builder removed both
  causes.
- **The planner underestimates by up to 2.2× at 20M** on ABCA-4, and
  overestimates Xenium by up to 1.7×. It needs to model the build peak of the
  main process separately (Details 4).
- **Sizing (fitted, sparse-block builder):** with the AGF, about 22M cells on
  123 GB, 46M on 256 GB, 92M on 512 GB. See `summary-sparse-blocks.md` for
  the table, which supersedes this ladder's.

## Details

### 1. The ladder

Tiles are exact copies of one real dataset laid side by side with gaps
(`make_tiles.R noise=none layout=separate`): ABCA-4 (Allen Zhuang-ABCA-4, 3
sections, 162,578 cells per copy) ×31, ×62, ×123; Xenium Prime 5K mouse brain
(63,162 cells per copy) ×79, ×158. 5M and 10M ABCA-4 tiles hold the expression
in memory (`dgCMatrix`); 20M ABCA-4 and all Xenium tiles hold it on disk
(BPCells). 20 PCs, λ = 0.2, per-sample scaling. Chunk sizes: ABCA-4 20,000
(M = 0) or 10,000 (M = 1); Xenium 2,000. Workers chosen by
`R/choose_cores.R` (budget 95 GB) unless stated.

### 2. Time and memory per run

Minutes are wall time of the whole PCA; "main" is the peak RSS of the main
process; "total" is the PSS peak of the whole process tree (memwatch).

| data | cells | M | method | workers | minutes | main GB | total GB | planner GB |
|---|---|---|---|---|---|---|---|---|
| ABCA-4 | 5.0M | 0 | lazy | 16 | 2.1 | 24.1 | 37.1 | – |
| ABCA-4 | 5.0M | 0 | rsvd (defaults) | 16 | 5.3 | 16.0 | 65.3 | 57.9 |
| ABCA-4 | 5.0M | 0 | gram | 16 | 2.8 | 15.8 | 63.1 | 59.2 |
| ABCA-4 | 5.0M | 1 | rsvd (defaults) | 16 | 9.6 | 32.1 | 81.3 | 75.9 |
| ABCA-4 | 5.0M | 1 | gram | 16 | 5.7 | 32.6 | 83.4 | 78.8 |
| ABCA-4 | 10.1M | 0 | lazy | 16 | 5.5 | 47.0 | 47.0 | – |
| ABCA-4 | 10.1M | 0 | rsvd (defaults) | 16 | 13.1 | 30.2 | 86.9 | 69.7 |
| ABCA-4 | 10.1M | 0 | gram | 4 | 20.0 | 29.9 | 44.5 | 36.5 |
| ABCA-4 | 10.1M | 1 | rsvd (defaults) | 10 | 34.2 | 61.6 | 92.4 | 69.1 |
| ABCA-4 | 10.1M | 1 | gram | 9 | 19.3 | 61.7 | 97.5 | 67.1 |
| ABCA-4 | 20.0M | 0 | lazy | 3 | 30.0 | 101.5 | 101.5 | – |
| ABCA-4 | 20.0M | 0 | rsvd (defaults) | 9 | 47.6 | 29.6 | 71.8 | 46.3 |
| ABCA-4 | 20.0M | 0 | gram | 9 | 22.6 | 29.6 | 102.1 | 47.0 |
| ABCA-4 | 20.0M | 1 | rsvd (defaults) | 6 | 171.2 | 96.2 | 123.7 | 57.7 |
| ABCA-4 | 20.0M | 1 | gram | 6 | 82.8 | 94.7 | 118.1 | 58.7 |
| Xenium | 5.0M | 0 | rsvd (defaults) | 16 | 20.6 | 7.7 | 52.0 | 86.4 |
| Xenium | 5.0M | 0 | gram | 12 | 20.6 | 17.7 | 64.4 | 85.6 |
| Xenium | 5.0M | 1 | rsvd (defaults) | 12 | 43.8 | 25.3 | 77.2 | 94.0 |
| Xenium | 5.0M | 1 | gram | 8 | 52.5 | 29.9 | 88.6 | 94.8 |
| Xenium | 10.0M | 0 | rsvd (defaults) | 16 | 55.4 | 14.4 | 74.3 | 91.3 |
| Xenium | 10.0M | 0 | gram | 15 | 44.0 | 21.8 | 88.5 | 80.3 |
| Xenium | 10.0M | 1 | rsvd (defaults) | 10 | 133.9 | 48.2 | 88.3 | 88.5 |
| Xenium | 10.0M | 1 | gram | 4 | **out of memory** | 42 | 119.6 | – |

(The 20M ABCA-4 runs with the AGF used 6 fixed workers, not the chooser's 2:
the chooser scaled the 10M build peak, which includes the in-memory matrix,
whereas the 20M tile is on disk; and with 2 workers the neighbour search
alone took about 40 minutes.)

Figures: `figs/time_vs_cells.png`, `figs/memory_vs_cells.png`,
`figs/time_split.png` (neighbours, statistics, products).

### 3. The exact-copy check

Each copy's rows of the embedding are compared with copy 1's (20 copies
checked per run, always the first and last). Pass: sin θ ≤ 1e-6 over all 20
PCs and kNN Jaccard ≥ 0.999.

- All 19 chunked runs (rsvd and gram): worst sin θ 3.3e-8 to 4.7e-8, Jaccard
  1.0. This is rounding error (the measurement floor is about 3e-8).
- The lazy operator (irlba) gave worst sin θ 1.5e-5 to 3.3e-5 over all 20
  PCs, with the first 5 at 3e-8 and Jaccard ≥ 0.99998: irlba's stopping
  tolerance leaves the last components slightly inexact. It is not a
  chunking error.
- The check proves that chunking and parallelism introduce no error. It does
  not prove accuracy: rsvd at the defaults also passes, because identical
  copies get the same inaccurate answer.

Figure: `figs/copy_check.png`.

### 4. The planner against the measured peak

`planBanksyAGF()` predicted within 25% for most 5M runs, but:
- on ABCA-4 at 20M it predicted 47–59 GB against 102–124 GB measured (up to
  2.2×);
- on Xenium it overestimated by up to 1.7× (rsvd at M = 0).

The cause, found with a probe of the main process (1.14M ABCA-4 cells, M = 1,
gram): the main process's peak (6.95 GB there) occurs while the sparse
neighbour weight matrices are built, before any worker exists. During the
passes it holds only 55–60% of that (3.8–4.2 GB). So two constraints must be
modelled separately: (a) the build peak, about 2.4 KB per cell of it
temporary; (b) the pass-time main process plus the workers. Estimating the
per-worker memory as (total − main peak) / workers is therefore too low.
Figure: `figs/planner_vs_measured.png`.

### 5. Failures

All are memwatch rows with exit code 137 (killed for lack of memory).

| run | workers | peak GB | cause |
|---|---|---|---|
| ABCA-4 10M, M = 0, gram | 16 | 123.0 | copy-on-write of the main heap in workers (below) |
| same, retry | 16 | 123.2 | same |
| same, retry | 8 | 36.8 | **not a genuine OOM**: 21 orphaned workers of the earlier attempts held about 75 GB |
| same | 4 | 44.5 | succeeded |
| Xenium 10M, M = 1, gram | 4 | 119.6 | the same mechanism, with a 15,000 × 15,000 matrix per worker; five comparison jobs (about 35 GB) were running beside it and may have hastened the kill |

*Why gram needed so much more than rsvd at 10M when the two were equal at 5M
(63 against 65 GB).* Per-process sampling of the failed 16-worker attempt
showed each worker's private memory rising from about 3.5 to about 7 GB
within 40 s in the last pass: 99 GB in the workers plus 28 GB in the main
process. The explanation that fits: a full garbage collection in a worker
marks every object of the inherited main-process heap, above all the 10
million cell-name strings; marking writes to object headers, so the kernel
copies those pages into the worker (copy-on-write). The cost grows with n.
Stated as a hypothesis; it is consistent with the timing and with the fix
(the sparse-block builder accumulates in place and needs no full collection
in workers, and Xenium 10M gram with the AGF then ran on 8 workers at 82 GB).

*Orphans.* When the kernel kills the main R process, its forked mclapply
workers survive with parent pid 1 and keep their memory. A reaper (tmux
"reaper") killed them during the runs; the sparse-block builder now checks in
each worker that its parent is alive.

### 6. The garbage-collection fix (commits c1f36fd, 344ab7d)

A forked worker inherits the main process's GC trigger, which suits a heap
of tens of GB; temporaries therefore pile up. Collecting the young generation
after each chunk, and fully when memory in use has grown by 256 MB:

| collection after each chunk (1M ABCA-4, M = 1, gram, 4 workers) | peak GB | seconds |
|---|---|---|
| young only | 23.4 | 170 |
| full every chunk | 17.0 | 207 |
| full after 256 MB growth (shipped) | 18.8 | 181 |

Xenium 1M, M = 0, gram, 8 workers: 117 GB before the fix, 53 GB after.

### 7. Sizing

Fitted from this ladder: build peak of the main process 4.7–4.8 GB per million
cells with the AGF (on disk), 6.1–6.5 (in memory); 1.5–3.5 without the AGF.
With 10% headroom this gives, with the AGF, about 22M cells on 123 GB. The
table for 256 and 512 GB is in `summary-sparse-blocks.md`, refitted with the
new builder (whose per-worker memory no longer grows with n).

### 8. Next steps (as of this ladder)

- Reduce the build peak of the neighbour weight matrices (about 2.4 KB per
  cell of temporaries).
- Avoid full GC in workers; accumulate in place; guard against orphans (all
  done in the sparse-block builder, commit 029d5ea).
- Refit the planner with the two separate constraints of section 4.
