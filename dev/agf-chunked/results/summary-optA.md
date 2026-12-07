# Option A: threads inside one gram process

Dates: 6–7 December 2026 (US Pacific). Branch `feat-agf-threads` (not
pushed). Machine: an **r5a.2xlarge** (AMD EPYC 7571, 2017, AVX2; 8 vCPUs =
4 physical cores × 2 hyperthreads; 62 GB), not the r8a.4xlarge of the
earlier runs. Data: `optA_bench.csv`, `optA_mem.csv`, `optA_equality.csv`;
queue scripts `~/runs/run_optA3.sh`; profile `~/runs/optA_profile.log`.

Terms. **build**: rebuilding a chunk's columns of the BANKSY matrix Z from
the expression matrix. **multiply**: adding Z_J Z_Jᵀ into the F × F matrix G
(BLAS `dsyrk`). **num_threads**: the new option; the OpenMP threads of the
builder kernels and the BLAS threads of the process. "1 thread" rows leave
OpenBLAS at its default (all 8 vCPUs), so they measure a serial builder with a
threaded multiply: the configuration Option A has to beat.

## Headlines

- **Option A works and is exact.** `agf_control$num_threads` runs the
  covariance method in one process with one G. Every thread count gives the
  same embedding (sin θ ≤ 8e-8 against 1 thread, 12 comparisons). The
  builder kernels are bitwise identical for any thread count. The full test
  suite passes.
- **Its value is memory, not speed of the build.** One process holds one G:
  24 GB (Visium HD crop, F = 51,639) and 32 GB (MOSTA crop, F = 60,627),
  whatever the thread count. Two forked workers on the Visium HD crop
  without the AGF took 56 GB against 12 GB, and were slower (936 s against
  684 s).
- **On whole-transcriptome crops the multiply is 90–95% of the time.**
  Visium HD with the AGF: 1,507 s, of which 1,367 s multiply and 46 s build
  (8 threads). It improves up to 4 threads (the physical cores) and not
  beyond: 2 BLAS threads 2,088 s, 4 or 8 threads about 1,365 s.
- **Threading the builder kernels gives only 1.2–1.25×.** Build time from 1
  to 8 threads: Visium HD 57 → 46 s; ABCA-4 (1.1M cells) 496 → 402 s. The
  profile shows why: the two C++ kernels are about 5% of the CPU time; the
  rest of the build is R-level work (Matrix column subsetting, garbage
  collection, dense conversion).
- **My earlier inference was wrong.** From the r8a crops I took the
  statistics pass as one build and concluded that building was three
  quarters of the time. Here the statistics pass is 81 s of which only 20 s
  is building; the rest is the row statistics in R. On whole-transcriptome
  panels the multiply, not the build, is the main cost.
- **Workers combined with threads deadlock** (libgomp is not fork-safe once
  the main process has run an OpenMP region). Until workers are made
  fork-free, `num_threads > 1` with `num_cores > 1` falls back to one thread
  per worker, with a warning.

## Details

### 1. What was built

- `src/agf_chunk.cpp`
  - `agf_sparse_dense_product(..., nthreads, absval)`: OpenMP over output
    columns; each column is written by one thread and summed in a fixed
    order, so the result does not depend on the thread count. `absval` moves
    the |·| of H0 into the loop.
  - `agf_sparse_dense_modulus(...)`: the AGF block sqrt(re² + im²) in one
    loop, without the 2m-column intermediate.
  - `agf_blas_threads(n)`: sets the BLAS thread count at run time by looking
    up `openblas_set_num_threads` (or the BLIS or MKL setters) with `dlsym`;
    returns the old count, or −1 if none is found. No new link dependency.
- `R/agf_chunked.R`
  - `agf_control$num_threads` (default 1, so nothing changes for existing
    users). With `num_cores > 1` it falls back to 1 per worker, with a
    warning (section 4).
  - `.agfReduceChunks(num_threads)`: sets the BLAS threads in the process
    that does the work, and restores them afterwards.
  - Per-pass build timers: `diagnostics$build_timings` (NA with workers,
    whose clocks are not returned).
- Tests: the kernels are bitwise identical across 1, 2 and 4 threads; the
  fused modulus equals the old two-step computation exactly; `num_threads`
  alone, and with workers (with the warning), gives the same PCs; build
  timings are reported. `test-agf-chunked.R`: 71 expectations pass. Full
  suite (`devtools::test()`): no failures.

### 2. Measurements

gram, dense blocks, 1 process, 20k-cell crops (chunk 500) and the 1.1M-cell
ABCA-4 tile (chunk 10,000), with the AGF unless marked. Seconds.

| data | threads | total | build (all passes) | multiply | statistics pass | main GB |
|---|---|---|---|---|---|---|
| Visium HD | 1 | 1,522 | 57 | 1,372 | 83 | 24.4 |
| Visium HD | 2 | 2,235 | 54 | 2,088 | 81 | 24.5 |
| Visium HD | 4 | 1,506 | 50 | 1,362 | 81 | 24.2 |
| Visium HD | 8 | 1,507 | 46 | 1,367 | 81 | 24.2 |
| Visium HD, chunk 2,000 | 8 | 1,573 | 139 | 1,349 | 94 | 26.5 |
| Visium HD, no AGF | 1 / 4 / 8 | 694 / 686 / 684 | 32 / 29 / 31 | 611 / 609 / 603 | 45–46 | 12.0 |
| MOSTA | 1 / 8 | 2,101 / 2,035 | 69 / 55 | 1,918 / 1,877 | 86 / 83 | 32.6 |
| MOSTA, no AGF | 1 / 8 | 921 / 911 | 42 / 38 | 825 / 817 | 50 | 15.8 |
| ABCA-4, 1.1M cells | 1 / 2 / 4 / 8 | 1,198 / 1,284 / 1,105 / 1,096 | 496 / 422 / 413 / 402 | 274 / 446 / 266 / 270 | 324 / 287 / 292 / 288 | 7.8 |

"Multiply" is the covariance pass minus its build time. The 2-thread rows
are slower than the 1-thread rows because those leave OpenBLAS at 8 threads.

*The multiply.* `dsyrk` runs at about 40 GFLOP/s here (5.3e13 flops in 1,365
s on the Visium HD crop), flat from 4 threads up: the 8 vCPUs are 4
physical cores, and hyperthreads add nothing to dense arithmetic. A wider
chunk (2,000 cells) did not help the multiply and made the build slower. For
comparison, the r8a.4xlarge (16 cores, AVX-512) did the whole Visium HD crop
in 203 s with 16 BLAS threads (`ec2v5_bench.csv`): this machine is about 7×
slower, and the difference is the hardware.

*The build.* 1.2–1.25× from 1 to 8 threads. Profile of ABCA-4 with 8 threads
(CPU time summed over threads): multiply 60%; chunk build 19%, within which
the C++ kernels are 138 s (5%), Matrix column subsetting 108 s, and garbage
collection about 200 s; the row statistics 128 s. To parallelise the build
it must be moved into one C++ function that reads the CSC slots of X
directly and writes the scaled chunk, so that no Matrix subsetting and no
per-chunk R allocation remain.

*The statistics pass* spends most of its time on row statistics in R (61 of
81 s on the Visium HD crop, 155 of 288 s on ABCA-4), not on building.

### 3. Memory

One process holds one G, whatever the thread count: Visium HD 24 GB, MOSTA
32 GB, Visium HD without the AGF 12 GB. Two forked workers on the latter
(the fallback of `num_cores = 2, num_threads = 4`) took 55.6 GB and 936 s,
against 11.5 GB and 684 s for one process with 8 threads. On the r8a at 10M
cells with the AGF, where gram would hold 21–29 GB per worker, this is the
difference between two or three workers and the whole machine.

### 4. Workers combined with threads

The first test of `num_cores = 2, num_threads = 2` hung: two forked workers
at 0% CPU for 10 minutes, right after a test that had run OpenMP with 2
threads in the main process. GNU OpenMP (libgomp) keeps a thread pool that
does not survive `fork()`; a child that enters a parallel region then waits
for threads that do not exist. The conservative remedy, as instructed: with
workers, threads are switched off (one per worker), with a warning. The
proper remedy is workers that are not forked (PSOCK clusters or callr), or
an OpenMP runtime that is fork-safe.

### 5. Caveats

- 4 physical cores, not 16; AVX2, not AVX-512. The proportions of build and
  multiply on the r8a.4xlarge will differ: there the multiply is about 7×
  faster, so the build and the statistics pass weigh more.
- Expression on disk (BPCells) is read in R and stays single-threaded.
- The strictly serial baseline (BLAS forced to 1 thread) was dropped to fit
  the time; the queue was cut at 11:05 pm PST when the machine turned out
  slower than planned (nothing failed).

### 6. What follows

1. A single C++ chunk builder (CSC slots in, scaled dense chunk out, OpenMP
   over columns): the only way to make the build scale with threads.
2. Row statistics in C++ (they dominate the statistics pass).
3. Fork-free workers, so that workers and threads can be combined.
4. Measure on the r8a.4xlarge: 1 process × 16 threads on the
   whole-transcriptome crops and at 10M cells.

## Addendum: the r8a.4xlarge (16 cores, AVX-512), 7 December 2026

Data: `r8a_bench.csv`, `r8a_mem.csv`, `r8a_equality.txt`; queue
`~/runs/run_r8a.sh`. All gram embeddings agree across thread counts and
chunk sizes to sin θ ≤ 5.2e-8.

**Note on the "1 thread" rows:** `num_threads = 1` does not touch BLAS, so
OpenBLAS ran at its default (all 16 cores). Those rows are "serial builder,
16-thread multiply", not a serial run.

**Headlines**
- **The OpenMP builder barely matters; BLAS threads do.** Visium HD crop
  with the AGF, one process: 16 threads 154 s, "1 thread" (16 BLAS) 160 s,
  8 threads 181 s, 4 threads 239 s. The covariance pass falls from 189 s
  (4 BLAS threads) to 104 s (16).
- **The largest remaining serial piece is the row statistics in R:** the
  statistics pass is 38 s, of which 6 s is building. That is a quarter of
  the total; computing the statistics in C++ would bring gram to about
  120 s.
- **On the whole-transcriptome crops, with the AGF, on the full machine:**

  | crop | gram, 1 process × 16 threads | rsvd 16 it, 16 workers | rsvd 32 it, 16 workers |
  |---|---|---|---|
  | Visium HD | 154 s, 23 GB total | **109 s**, 36 GB | 200 s, 35 GB |
  | MOSTA | 195 s, 32 GB | **131 s**, 38 GB | 229 s, 43 GB |

  gram is 1.4–1.5× slower than rsvd at 16 iterations (overlap 0.98) and
  1.2–1.3× faster than rsvd at 32 (agreement 5e-4), and is exact. One G per
  process makes it fit at 10M (about 50 GB main + 21–29 GB G).
- **At small F, workers still win:** ABCA-4 1.1M (F = 3,366): one process
  × 16 threads 231 s, 16 forked workers 66 s. The build there is R-level
  work that threads cannot share. Fork-free workers combined with threads
  remain the next step.
- **Larger chunks (2,000 cells) do not help** (153 s against 154 s).
- **To fix:** forked workers with `num_threads = 1` inherit OpenBLAS's
  default thread count, so 16 workers can start 16 BLAS threads each. Set
  BLAS to `num_threads` in every forked worker, not only when it is above 1.
