# Chunked AGF PCA: handoff and work plan

This file is for a Claude Code session (or a person) picking up the work on a
large machine, e.g. an EC2 instance with 128-256 GB RAM and 16-64 cores. It is
self-contained: the laptop-side notes and memory are not in git.

## 1. Context

- **Package:** Banksy (`prabhakarlab/Banksy`), an R/Bioconductor package for
  spatial clustering. Maintainer: Joseph Lee (`jleechung`). The person driving
  this work is Vipul Singhal, a co-author.
- **Branch:** `feat-agf-rsvd`, on Vipul's fork `vipulsinghal02/Banksy`
  (remote `fork`), made from upstream `devel` at 1.9.6.
  - Push only to `fork`.
  - Don't push to `prabhakarlab` or open a PR unless Vipul asks.
- **Working style:**
  - Vipul prefers short, direct answers.
  - He runs workflows he needs to understand himself.
  - Claude may run tests and experiments itself.
  - Ask before anything outward-facing (pushing to upstream, posting on
    GitHub).
- **Background reading:**
  - `dev/agf-chunked/notes/agf_rsvd_slides.pdf`, the short version as slides.
    Its supplement covers M = 0, Krylov vs. power iteration, block Krylov, the
    hybrid AGF and the chunk-builder kernel.
  - `dev/agf-chunked/notes/agf_randomized_svd.pdf`, a 24-page explanation of
    why the AGF needs this and how it works. Sections 4–8 matter most.
  - `notes/agf_rsvd_demo.py`, the Python simulation behind the PDF's numbers.

### The problem in one paragraph

BANKSY's PCA runs on Z = [√(1−λ)·zscore(X); √(2λ/3)·zscore(H0); √(λ/3)·zscore(H1)],
a 3g × n matrix (g genes, n cells).
- Without the AGF (M = 0), the lazy path in `R/lazy.R` never builds Z. It
  multiplies through X and the neighbour matrix W, using (XW)v = X(Wv).
- The AGF H1 = |X C| has a modulus, so it isn't linear and that trick fails.
- Dense Z at 10M cells × 5k genes is 1.2 TB.
- The fix is to rebuild Z one chunk of cells at a time on every pass. A chunk's
  columns depend only on those cells and their spatial neighbours. A solver
  that needs only a few passes then runs on top of the chunks.

## 2. What is implemented (all on this branch)

**`R/agf_chunked.R`** (new)
- **Entry point:** `runBanksyPCA(se, use_agf = TRUE, lazy = TRUE, ...)`, which
  dispatches to `.runBanksyPCA_agf`.
- **Settings:** `agf_control = list(...)`. Defaults are in `.agfControlDefaults`:
  - `method = "rsvd"`
  - `n_iter = 4`
  - `oversample = 10`
  - `tol = NULL`
  - `chunk_size = NULL` (derived from `mem_per_worker_gb = 2`)
  - `num_cores = 1`
  - `center = TRUE`
- **Chunk builder** (`.agfChunkRaw`): computes P = X · cbind(W0, Cre, Cim)[, J]
  and returns `rbind(own, |H0|, |H1|)`. Centring is folded into the
  coefficients: c_ij = w_ij·e^{iφ} − s_j/k_j.
  - **In-memory dgCMatrix X:** C++ kernel `agf_sparse_dense_product`
    (`src/agf_chunk.cpp`). It scatter-adds each neighbour's nonzeros straight
    into a dense result, so the work scales with nnz.
  - **Any other backend** (base matrix, BPCells, DelayedArray): reads the
    neighbour slice `X[, nb]`, densifies it, then does dense × sparse.
  - **Measured on the laptop:** one 3,639-cell chunk of DLPFC (2,000 genes),
    X randomly thinned to each density, times in seconds:

    | X density | Matrix sparse×sparse | densify + dense×sparse | C++ kernel |
    |---|---|---|---|
    | 52% | 1.02 | 0.25 | 0.21 |
    | 26% | 1.26 | 0.28 | 0.11 |
    | 13% | 1.05 | 0.30 | 0.061 |
    | 6% | 0.66 | 0.28 | 0.039 |
    | 3% (Xenium 5K-like) | 0.42 | 0.27 | 0.032 |

    Matrix's sparse × sparse product never wins: its result is nearly dense
    (each column mixes ~75 neighbour columns). The kernel is 1.2× faster
    than densifying at 52% and 8.5× at 3%, with identical results (1e-15).
- **Chunk order:** chunks are spatially compact (Morton/Z-order key) and
  sorted by group first.
- **Pass 1, statistics:**
  - Per-row mean, M2, min and max, merged with Chan's formula.
  - Optionally per group (`split_scale`).
  - Constant rows are scaled to 0, matching `scaler()`'s NaN → 0.
  - Without per-group scaling, the same pass also accumulates
    T = Σ R_J R_Jᵀ P. That gives the start product D(T − nμμᵀP) for every λ,
    saving one pass.
- **`method = "rsvd"`:**
  - Subspace iteration in feature space: Y ← Σ_J Z_J (Z_Jᵀ Q).
  - Then a final Rayleigh–Ritz pass.
  - Passes: `n_iter + 2` without groups, `n_iter + 3` with per-group scaling.
  - **Stopping rule (`tol`):** after each power pass it records the captured
    variance (sum of the top-npcs eigenvalues of QᵀY, divided by total
    variance), at no extra cost. It stops early when the relative gain is
    below `tol`.
- **`method = "gram"`:** exact. Accumulates the F × F covariance G = Σ Z_J Z_Jᵀ,
  then `eigen()`, then a pass to compute the embeddings. 3 passes, F² memory
  per worker. This is the reference for all accuracy work.
- **Parallelism:** `num_cores` forked workers (`parallel::mclapply`, unix
  only). Chunks are dealt round-robin. Each worker returns an F × ℓ partial
  sum (or F × F for gram).
- **Determinism:** PC signs are fixed (largest loading positive). Results are
  identical across chunk sizes and worker counts (tested to 1e-8).
- **Diagnostics:** in `metadata(se)$BANKSY_agf$lam<λ>`: passes, n_iter used,
  captured-variance trace, gains, Ritz values and per-pass timings.
- **Memory:**
  - `planBanksyAGF(n_cells, n_genes, ram_gb, cores, ...)` (exported)
    recommends `chunk_size` and `num_cores` and prints a breakdown.
  - `.agfCheckMemory` warns during a run if the estimated peak exceeds RAM.
  - **The model's constants are guesses until Phase 2 measures them:** five
    F × chunk dense buffers per worker, 1.5 GB R base, and a 15% / 4 GB
    headroom.

**`R/reduction.R`**
- The lazy branch now accepts M ∈ {0, 1} and rejects anything else.
- New `agf_control` argument.
- Docs updated.

**Tests**
- `tests/testthat/test-agf-chunked.R`: 21 expectations. Chunks rebuild
  `getBanksyMatrix` exactly; gram matches dense (scaled, unscaled, grouped);
  rsvd recovers leading PCs; chunk and worker invariance; `tol`; argument
  errors; the planner.
- `test-lazy.R`: "rejects the AGF" became "takes M = 1, rejects M = 2".
- All pass, together with test-lazy, test-reduction, test-computation and
  test-sparse-matmul.

**Results so far** (laptop, simulated rings, 4k cells, 120 genes)
- **Gram vs. standard path:** sin θ(top 10) = 6e-8.
- **rsvd (as in the Python demo):** the top 5 PCs converge fast
  (sin θ 1e-2 → 3e-5 → 4e-8 at n_iter 1/4/8). Directions in the flat noise
  bulk never converge.
- **Expected consequence:** the 50-PC kNN graph changes about as much as using
  35–40 PCs instead of 50. Whether that matters is what Phase 1 decides.

**First real-data sweep** (laptop, DLPFC 151673: 3,639 spots, 2,000 HVGs,
λ = 0.2, npcs = 20, k_geom = 15/30; `sweep_params.R` with 2 start seeds)

| run | passes | time (s) | sin θ top 5 | sin θ top 10 | kNN Jaccard vs exact | ARI vs truth |
|---|---|---|---|---|---|---|
| exact (gram) | 3 | 32 | 0 | 0 | 1 | 0.483 |
| standard irlba (dense) | – | 7 | 8e-8 | 7e-8 | ≈1.000 | 0.492 |
| exact with 15 PCs | – | – | – | – | 0.634 | – |
| exact with 10 PCs | – | – | – | – | 0.491 | – |
| rsvd n_iter=2 | 4 | 7 | 0.04 | 0.6 | 0.42 | 0.36–0.51 |
| rsvd n_iter=4 | 6 | 11 | 3e-3 | 0.4 | 0.50 | 0.45–0.48 |
| rsvd n_iter=8 | 10 | 19 | 2e-5 | 0.05–0.08 | 0.61 | 0.47 |
| rsvd n_iter=8, oversample 20 | 10 | 22 | 2e-5 | 0.04 | 0.67–0.68 | 0.43–0.44 |
| rsvd tol=1e-2 / 3e-3 | 6 / 8 | 11 / 15 | (stopped at n_iter 4 / 6 on both seeds) | | | |

What this run shows:
- **The rsvd tail is worse on real data than on the simulation.** The
  spectrum is flat after the first few PCs, so with npcs = 20 most components
  sit in the noise bulk. Even n_iter = 8 only matches the kNN graph of "exact
  with 15 PCs".
- **Clustering ARI against truth** is within about ±0.05 of exact. With only 2
  seeds that's not conclusive; use at least 5.
- **Leiden is very seed-sensitive here.** At resolution 0.5, ARI between seeds
  of the same exact embedding was 0.78–0.98. Even standard irlba (kNN Jaccard
  ≈ 1) gave ARI 0.87 against exact. So `ari_vs_exact` is mostly Leiden noise
  on this dataset; trust `jaccard` and `sin_*` more. (`leiden_labels` now
  sorts neighbour lists, so identical kNN sets give identical graphs.)
- **New question for Phase 1/2: is exact `gram` the better default?** It has
  no accuracy question at all. Its cost is F²·n flops in one BLAS-3 pass plus
  a partial eigensolve. rsvd costs ~4·F·n·ℓ per pass but needs about 10
  passes, and each pass also rebuilds the chunks (sparse work). Here gram
  (32 s) vs rsvd n_iter=8 (19 s) were within 2×, on R's slow reference BLAS.
  For g ≤ ~2–3k genes gram may win outright. Measure both with an optimised
  BLAS.
- **BLAS matters a lot.** The laptop R uses reference BLAS (`libRblas`), and
  the dense `Z Zᵀ Q` step ran at about 2.6 GFLOP/s. On EC2, use OpenBLAS or
  MKL (check `sessionInfo()`, which shows BLAS/LAPACK). Decide BLAS threads
  vs. forked workers by measurement.

### Known environment issues (laptop; may recur)

- **igraph:** igraph < 2.1 doesn't export `as_undirected`, which
  `R/cluster.R` imports, so the package fails to load. Fix by updating
  igraph. Don't change the import.
- **C++ standard:** `src/banksy_lazy.cpp` needs C++11 or newer. A
  `~/.R/Makevars` with `CXX=g++` and no `-std` breaks it.
- **roxygen2 7.3.3 vs 7.3.2:** 7.3.3 reorders NAMESPACE and deletes
  `man/dim.BanksyLazy.Rd`. Don't commit that churn. Copy only the Rd files
  you changed, and keep `RoxygenNote: 7.3.2`.

## 3. Setup on the big machine

```bash
git clone -b feat-agf-rsvd https://github.com/vipulsinghal02/Banksy.git
cd Banksy
git remote add upstream https://github.com/prabhakarlab/Banksy.git
# R >= 4.4, Bioconductor; then in R:
#   BiocManager::install(c("SpatialExperiment", "spatialLIBD", "ExperimentHub",
#     "scuttle"), update = FALSE)
#   install.packages(c("igraph", "leidenAlg", "dbscan", "irlba", "aricode",
#     "uwot", "RcppHungarian", "data.table", "testthat", "devtools"))
#   remotes::install_github("bnprks/BPCells/r")   # needs libhdf5-dev
R CMD INSTALL .
Rscript -e 'devtools::test(filter = "agf-chunked|lazy|reduction")'
```

- Run long jobs as scripts inside `tmux`, not in RStudio Server.
- Measure memory with `dev/agf-chunked/memwatch.sh` (it sums PSS over the
  master and its forked workers). `/usr/bin/time` only sees the largest
  single process.
- **BLAS threads:** with `num_cores > 1`, set `OPENBLAS_NUM_THREADS=1` (or
  `OMP_NUM_THREADS=1`) so workers don't oversubscribe. With `num_cores = 1`,
  also try letting BLAS use threads. That's an alternative to forked workers
  worth comparing.

## 4. Scripts (`dev/agf-chunked/R/`)

All take `key=value` arguments (vectors comma-separated) and append rows to a
CSV as they go.

| Script | Purpose |
|---|---|
| `common.R` | metrics (sin θ, kNN Jaccard, Leiden, ARI), `run_agf`, `run_standard`, peak RSS |
| `load_data.R` | `load_dataset("dlpfc:151673+151674")`, `"dlpfc:all"` (all 12 samples) or `"rds:/path.rds"`. Samples are placed apart in space with `stagger_units()` (in `common.R`). Returns an SPE with assays `data` (log-normalised HVGs) and `counts`, plus colData `truth` and `sample` |
| `step0_m0_vs_m1.R` | Is the AGF worth it? M=0 vs M=1 against truth over Leiden seeds and resolutions |
| `sweep_params.R` | Accuracy grid: oversample × n_iter × start seed, plus `tol` runs, against exact gram, with yardsticks (standard irlba at other seeds, exact with npcs−5 / −10 PCs, Leiden seed noise) |
| `make_tiles.R` | Tiled copies for **time, memory and the exact-copy check, not accuracy**. Options: `layout=separate` or `abutting`, `noise=none` or `poisson`, several source samples, BPCells or dgC (Phase 3a) |
| `check_copies.R` | Exact-copy check: every copy's embedding vs. the original's (Phase 3a) |
| `prep_external.R` | Converts Xenium bundles or an AnnData h5ad + metadata CSV (e.g. Allen MERFISH) into the RDS that `rds:` loads. **Not yet run on real files** |
| `bench_scale.R` | One timed run (`method`, `n_iter`, `chunk_size`, `num_cores`, `group`) and its planner prediction. Records the tile layout and the neighbour-search time; `save_emb=` keeps the embedding for `check_copies.R`. Run it under `memwatch.sh` |

## 5. Experiments

### Phase 0: is the AGF worth it? (cheap; do first)
- **What to run:** `step0_m0_vs_m1.R` on each DLPFC sample (12) and on
  STARmap PLUS, at λ = 0.2 and 0.8.
- **Note:** the package vignettes no longer use the AGF for these datasets.
- **What to look for:** if M = 1's ARI against truth doesn't beat M = 0's by
  more than the seed-to-seed spread, report it. The scalable AGF then needs a
  different motivating dataset (gradient-rich tissue).

### Phase 1: accuracy and default settings
Run `sweep_params.R`, including `npcs=20` (package default) and `npcs=50`, on:
- DLPFC samples one at a time and in groups of four (exercises
  `group = "sample"` and per-group scaling);
- STARmap PLUS well11 (43k cells, 1,022 genes);
- one or two unlabelled mid-size datasets where the standard path still fits:
  dense Z costs about 5 × 3g × n × 8 bytes, so g = 2000 and n = 300k is
  about 72 GB. Example: a 100–300k-cell Xenium 5K subset.

Questions to answer:
1. **How many power passes (`n_iter`) are needed** before the rsvd embedding
   is as close to exact as the yardsticks are? Concretely, all three of:
   - median `ari_vs_exact` ≥ median ARI of `leiden_seed` (Leiden's own seed
     noise);
   - `jaccard` ≥ `exact_<npcs−5>pcs`;
   - `jaccard` ≥ `standard_irlba` (what the current dense path itself gives).
2. **Does `oversample` (5, 10, 20, 40) buy more** than an extra pass of the
   same cost?
3. **Is a `tol` rule reliable?** Does it stop at about the n_iter from
   question 1 on every dataset? If yes, make `tol` the default (with an
   `n_iter` cap); if not, recommend a fixed `n_iter`.
4. **Is `ari_truth` the same** for rsvd and exact? (Any difference should be
   within seed noise.)

5. **Gram vs. rsvd, end to end:** at what (g, n) does exact gram stop being
   competitive in time (F²·n flops; F² × 8 bytes per worker)? If gram is
   within about 2× of rsvd at the accuracy rsvd needs, recommend gram up to
   that g. In that case rsvd is only needed for very wide panels (Xenium 5K:
   F = 15,000, so G is 1.8 GB per worker and eigensolving is still fine).

Pick the default as the cheapest setting (passes × cost) that meets
question 1's three criteria on every dataset. Update `.agfControlDefaults` and
the `runBanksyPCA` docs.

### Phase 2: performance model (mid-size, exact comparisons possible)
- **What to run:** `bench_scale.R` under `memwatch.sh`, over:
  - `chunk_size` ∈ {1000, 2000, 5000, 10000, 20000};
  - `num_cores` ∈ {1, 2, 4, 8, 12, 16, …up to the machine};
  - X as dgCMatrix vs. BPCells.
- **Outputs:**
  - Time per pass vs. chunk size: where does it flatten? (The guess: per-chunk
    overhead and border rereads stop mattering above about 5–20k cells.)
  - Speed-up vs. cores: sparse products are bandwidth-bound, so expect
    sublinear. Where does it stop paying?
  - Measured peak PSS vs. `planBanksyAGF()`'s `plan_peak_gb`. Recalibrate
    `.agfMemoryModel`: the factor-5 buffers, the base, and mclapply's return
    copies.
  - Update the planner's chunk-vs-cores policy from the data. It currently
    maximises workers first and then chunk size, which may be wrong if
    workers stop helping.
- **Goal:** `planBanksyAGF()` should output a statement like "on 16 cores /
  128 GB: num_cores = N, chunk_size = C, peak ≈ X GB, leaving Y GB",
  validated to within about 20%.

### Phase 2b: M = 0, a block solver on Joseph's operator vs. irlba
Can the randomized-SVD idea speed up the existing M = 0 lazy path? Background
and the math are in the supplement (slides S1–S9) of
`dev/agf-chunked/notes/agf_rsvd_slides.pdf`. The short version:
- **Don't rebuild dense chunks for M = 0.** Joseph's operator already gives
  exact products from sparse X. Dense chunks do ~1/density more arithmetic
  (about 25× for Xenium 5K).
- **Do try replacing irlba with a block solver on Joseph's operator.**
  `.banksy_lazy_mult(op, V)` (`R/lazy.R`) and the C++ kernels behind it
  already take an n × k matrix V, not just a vector.
  - irlba needs several hundred one-vector products in sequence. Each reads
    all of X (24 GB at 10M × 5k), so it's memory-bandwidth-bound.
  - A block method reads X about 2(q+2) times, each time for ℓ = 60 vectors.
    That's roughly 2× the arithmetic but far better use of cores and cache.

**Implement.** A small R loop like `.agfSolve`, calling `.banksy_lazy_mult` on
blocks. The first pass is Y = Z (Zᵀ Q0) with a random feature-space Q0
(2g × ℓ); scaling stats come from Joseph's precomputation. Two variants:
1. **Block rsvd:** q power passes, then Rayleigh–Ritz on Q.
2. **Block Krylov:** keep every Q_i. After q passes, K = orth([Q_0 | … | Q_q])
   is only 2g × (q+1)ℓ (e.g. 10,000 × 300). The final pass does
   Rayleigh–Ritz on span(K). It has the same number of passes as rsvd, and
   only the final pass is wider. The same change applies to `.agfSolve` for
   the AGF.

**Measure.** On the Xenium 5K tiles at 1M, 5M and 10M cells, and at the
largest size with X on disk (BPCells), record for each of: Joseph's lazy
irlba (current default), block rsvd (q = 2, 4, 8) and block Krylov (q = 2, 4):
- time for the PCA step alone;
- the number of times X is read;
- peak PSS;
- sin θ for the top 5, 25 and 50 PCs against a converged reference (irlba
  with tol = 1e-8);
- kNN Jaccard and Leiden ARI against that reference.

Note: `runBanksyPCA(lazy = TRUE)` coerces X to dgCMatrix
(`R/reduction.R`), so the on-disk arm has to call `.banksy_lazy_pca_core`, or
the new loop, without that coercion. `.banksy_forward` and `.crossmul` already
dispatch on non-dgCMatrix backends (issue #79).

**Predictions to score.** Anchor: Joseph's benchmark, 10M × 5.1k, 8 threads,
13 min for the whole `RunBanksy`.

| solver on Joseph's operator | PCA step | end to end | X reads | accuracy |
|---|---|---|---|---|
| irlba (now) | baseline | 13 min | several hundred | converged |
| block rsvd, q = 4 | 1.5–4× faster | ~8–11 min | ~12 | top PCs only: kNN Jaccard ~0.5–0.7 |
| block rsvd at irlba's accuracy | within 2× either way | – | ≥ 20 | converged |
| block Krylov, q ≈ 4–8 | ~2× faster | ~9–11 min | ~12–20 | converged, or nearly |
| any block method, X on disk | ≥ 10× faster than irlba on disk | – | – | – |
| dense chunk rebuild (the AGF way) | 1.5–3× slower | – | – | depends on q |

**Decision.** If block Krylov matches irlba's accuracy (kNN Jaccard ≥ 0.99)
at ≥ 1.5× the speed, or makes on-disk X practical, propose it to Joseph as an
option for M = 0. Otherwise, record that irlba stays.

### Phase 3: scale
- **Real atlases** (also used for accuracy wherever exact gram fits:
  F² × 8 bytes, e.g. g = 5000 needs 1.8 GB per worker).
  - **Allen Brain Cell Atlas MERFISH** (public S3, no credentials):
    `aws s3 ls --no-sign-request s3://allen-brain-cell-atlas/`.
    Zhuang-ABCA-1…4 (about 1,100 genes, millions of cells) and
    MERFISH-C57BL6J-638850 (about 500 genes, about 4M cells). They have cell
    metadata with coordinates per section and mapped cell-type labels.
    **Verify the exact paths and sizes.** Convert h5ad to BPCells with
    `BPCells::open_matrix_anndata_hdf5()` then `write_matrix_dir()`, and build
    an SPE with section-offset coordinates.
  - **10x Xenium Prime 5K public datasets** (about 5,000 genes, 100k–700k
    cells per dataset; download links on 10x's site). These are relevant to
    issue #68 (a 5K panel, 12 samples, 512 GB / 53 h in `clusterBanksy`).
  - **STARmap PLUS:** Shi et al. 2023, Broad Single Cell Portal SCP1830. It
    may need a Google login, in which case ask Vipul to download
    `well11processed_expression_pd.csv.gz` and `well11_spatial.csv.gz`.
    Conversion recipe: `vignettes/domain-segment.Rmd`, the "Data
    preprocessing" chunk. **The labels bundled in `inst/extdata/STARmap.rds`
    are BANKSY M=0 output, not ground truth.**
- **Tiles:** `make_tiles.R` (Poisson resampling) from the largest real
  dataset, up to 10M and 20M cells, with BPCells.
- **What to report:**
  - time and peak memory vs. n for rsvd (chosen defaults) and gram;
  - the M = 0 lazy path's time on the same data, for comparison;
  - where it breaks, and why.

### Phase 3a: multi-dataset vs. single-large-dataset

**Headlines**
- Large data comes in two shapes. They run different code paths, so test both:
  - **many datasets joined**, e.g. 200 sections of one atlas:
    `group = "sample"`;
  - **one large tissue**: `group = NULL`.
- **Synthetic data.** `make_tiles.R` produces both shapes:
  - `layout=separate`: copies in a grid with wide gaps, each copy its own sample;
  - `layout=abutting`: copies one cell spacing apart, all one sample.
- **Exact-copy check.** With `noise=none` (identical copies) and
  `layout=separate`, every copy's PCA embedding must equal the embedding of
  the small original. `check_copies.R` tests this at any size, so correctness
  at 10M+ cells is checked without an exact answer at 10M+ cells.
- **Real data:**
  - `dlpfc:all` (12 Visium samples, about 47k spots) is the accuracy test of
    the grouped path; exact PCA still fits.
  - Allen MERFISH and Xenium 5K are the real large sets, converted with
    `prep_external.R`.

**Details**

*What `group` does.* With `group = "sample"`:
- Neighbours are found within each sample separately (`.agfNeighbors`), so no
  cell ever gets a neighbour from another sample, whatever the coordinates.
- With `split_scale = TRUE` (the default when `group` is set), each row of
  the BANKSY matrix is z-scored with that sample's own mean and SD. This is
  the BANKSY convention for multiple samples, and acts as a crude batch
  correction.
- Spacing samples apart is therefore not needed for correctness. It is still
  useful:
  - plots stay readable;
  - it allows a free consistency check: a `group = NULL` run on the separate
    layout must find the same neighbours.

*How the two shapes differ in cost:*

| | many datasets (`group = "sample"`) | one tissue (`group = NULL`) |
|---|---|---|
| kNN | one small search per sample, run serially today | one search over all n cells (single-threaded kd-tree) |
| statistics per worker | 40 bytes × F × G (G = number of samples) | 40 bytes × F |
| rsvd passes | n_iter + 3 | n_iter + 2 |
| chunk order | by sample, then along the space-filling curve within each sample | along the curve over the whole slide |

- **Why there is one more pass with groups.** Without groups, the random
  start multiply is folded into the statistics pass. That works because the
  one set of scale factors D can be absorbed into the random start block
  (D⁻¹P is as random as P). With one set of scale factors per sample, it
  can't be absorbed, so the start needs its own pass.
- **Statistics memory.** 40 bytes is 5 numbers (n, mean, M2, min, max) × 8
  bytes, per feature per sample.
  - Example: Xenium 5K, F = 15,000 features, 2,000 tiles as samples:
    40 × 15,000 × 2,000 = 1.2 GB per worker.
  - `.agfMemoryModel` doesn't count this yet. Measure it and add it.
- **Expected effect of per-sample z-scoring.** It only matters for real,
  distinct samples. Copies have (almost) identical means and SDs, so
  per-copy and global z-scoring give nearly the same matrix. Test
  `split_scale = TRUE` vs `FALSE` on `dlpfc:all`.

*The exact-copy check: why every copy must match the original.*
1. **Setup:** N identical copies (`noise=none`), `layout=separate`.
2. **Same neighbours.** The gaps (at least 20 cell spacings) are far wider
   than any cell's distance to its 30th neighbour.

   **Distance ties have to be removed first.** On a Visium grid, many spots
   have their k-th and (k+1)-th neighbours at exactly equal distances: 42 of
   3,639 spots at k = 15 on DLPFC 151673. The kd-tree breaks such ties
   differently when the search runs over more cells. So even copy 1, at
   identical coordinates, got different neighbours in the big run than in
   the reference:
   - 26 of its 54,585 neighbour pairs at k = 15 differed;
   - the worst copy's sin θ was 9e-3, against 5e-8 to 9e-8 once the ties
     were removed.

   `make_tiles.R` therefore moves every source cell once, by up to
   0.001 × the cell spacing (`jitter`), with the same move in every copy.
   With ties gone, every cell's neighbours are copies of the original
   cell's neighbours.

   The same tie effect means that on real Visium data, `group = "sample"`
   and `group = NULL` can differ slightly even when samples are far apart.
   This is not a bug.
3. **Same columns.** So every column of the big BANKSY matrix (before
   z-scoring) is a copy of a column of the original's.
4. **Same z-scoring, up to one constant.**
   - With per-copy z-scoring, the statistics are identical.
   - With global z-scoring, the means are identical. The SDs differ by one
     factor, the same for every row, which comes from the n − 1
     denominators.
5. **Same covariance, times a constant.** So the big matrix's covariance is
   a constant times the original's. The PC directions are the same, and the
   ratios between eigenvalues are unchanged.
6. **The randomized SVD also matches**, as long as both runs use the same
   start:
   - the same random block P (the seed and F are the same);
   - the same start path, folded into the statistics pass or not.

   Without groups, both runs fold the start in.
   With groups, the reference uses copies 1 and 2, so it too has more than
   one group and takes the same separate start pass as the big run.
7. **So each copy's rows of the embedding equal the reference's rows,** up to
   a constant factor and floating-point summation order.

   The comparison metrics:
   - sin θ between the column spaces;
   - the smallest |correlation| over the top 5 PCs;
   - kNN Jaccard: the overlap of each cell's nearest-neighbour set in PC
     space, between copy and reference.

**What the check tests, and what it doesn't:**
- **It does test the plumbing** that only breaks at scale: chunking, workers,
  per-sample statistics, BPCells, and the 2^31-nonzero boundary.
- **Bonus.** The randomized SVD's convergence depends on the eigenvalue
  ratios, which copying leaves unchanged. So `n_iter` settings tuned on the
  original carry over to the tiled data.
- **It does not test** accuracy on genuinely diverse large data. That's
  Phase 1, plus real data where exact PCA fits.
- **The abutting layout is only approximate.** Cells near seams gain
  neighbours from the next copy.

*Choosing the source data:*
- Memory and speed depend on how dense X is: X takes about 60 GB at 10%
  nonzero for the sizes in Phase 3.
  - Visium spots are dense: a large share of HVGs are nonzero per spot.
  - Xenium and MERFISH cells are sparse.
- So tile a single-cell dataset for the scale runs. Keep DLPFC for accuracy.
- **Use `noise=none` for scale runs.** One run then gives both the timing and
  the exact-copy check. Use `noise=poisson` only when copies must not be
  identical, e.g. timing Leiden downstream, where identical copies would make
  degenerate kNN graphs.

*Runs:*
1. **Laptop plumbing (16 GB):** done; see "Laptop results" below.
2. **EC2:**
   1. Tile a Xenium 5K or MERFISH source to about 1M, 5M, 10M and 20M cells,
      in both layouts, with `noise=none` and BPCells above 2^31 nonzeros.
   2. Run `bench_scale.R` under `memwatch.sh`:
      - `group=TRUE` for separate, `group=FALSE` for abutting;
      - `save_emb=<path>.rds`.
   3. Run `check_copies.R emb=<path>.rds` on the same tiles.
   4. Report:
      - time per stage, including the neighbour search (`t_neighbors`);
      - peak memory;
      - the worst copy's sin θ and Jaccard;
      - the cost difference between the two layouts.
3. **Real:**
   - `dlpfc:all` through `sweep_params.R` with `split_scale` TRUE and FALSE;
   - Allen MERFISH (multi-section) and a Xenium 5K section (one tissue)
     through `bench_scale.R`.

*Pass criteria for `check_copies.R`:*
- worst-copy sin θ ≤ 1e-6 and kNN Jaccard ≥ 0.999 (not exactly 1, because
  rounding can swap two nearly equal k-th distances);
- for gram and rsvd, `group` TRUE and FALSE, `num_cores` 1 and > 1, and
  dgCMatrix and BPCells.
- **Why the threshold is 1e-6, not 1e-12.** sin θ is computed as
  √(1 − σ²), where σ is the smallest cosine between the two subspaces.
  Rounding error of about 1e-16 in σ² becomes about 1e-8 after the square
  root. So identical subspaces read as about 1e-8, not 0.

*Laptop results (2026-11-26).*
- **Setup:**
  - DLPFC 151673, 500 HVGs, k_geom = 15/30, npcs = 20, λ = 0.2;
  - n_iter = 4, chunk_size = 2000;
  - reference BLAS, so the timings mean nothing.
- **Geometry check** (30 nearest spatial neighbours, 4 copies, 14,556 spots):
  - `layout=separate`: 0 cells have a neighbour in another copy;
  - `layout=abutting`: 172 cells (1.2% of all cells) do.
- **Exact-copy check** with `noise=none`, all passing:
  - 4 copies: gram and rsvd × `group` TRUE and FALSE × 1 and 2 workers;
  - 2 source samples (151673 + 151674) × 3 copies, rsvd, both groupings.
  - Worst sin θ over all of these: 5e-8 to 9e-8. kNN Jaccard: 1. Smallest
    |correlation| over the top 5 PCs: 1.00000000.
- **Expected failures, which show the check is sensitive:**
  - abutting copies: worst sin θ 0.13, Jaccard 0.95 (seam neighbours);
  - Poisson copies: worst sin θ 0.96, Jaccard 0.18 (different noisy data).
    A Poisson replicate of a Visium spot has quite different PC-space
    neighbours from the original spot.
- **Saved embedding:** `bench_scale.R save_emb=` followed by
  `check_copies.R emb=` also passed.
- **`dlpfc:all`:** 47,681 spots, 12 groups. The grouped rsvd run took 7
  passes (n_iter + 3, as expected with per-sample scaling) and 23 s, of
  which the neighbour search took 3.8 s.
- **Not yet run:**
  - `prep_external.R`: no data on the laptop, and BPCells is not installed
    there;
  - `make_tiles.R backend=bpcells`, for the same reason;
  - anything above 2^31 nonzeros.

### Phase 4: optional optimisation (only after profiling)
Candidates, in order of expected value:
- **Block Krylov** (Musco & Musco 2015) instead of plain subspace iteration,
  if Phase 1 shows the tail converging too slowly. It's cheap here: keep every
  Q_i (each F × ℓ), and make only the final pass wider. See Phase 2b.
- **Hybrid:** compute the own and H0 rows of ZZᵀQ with Joseph's sparse
  operator, and rebuild only H1 densely.
  - Dense multiply: only g of the 3g rows stay dense, so about two thirds of
    it goes.
  - Rebuild: the H0 product goes (k₀ of the k₀ + 2k₁ neighbour terms), about
    20% at k_geom = 15/30.
  - The own and H0 rows then cost sparse work, 8·nnz·ℓ per pass, much less
    than the dense rows they replace.
  - Catch: the H0 forward product X(W M) needs all of M = ZᵀQ first (n × ℓ,
    ~5 GB at 10M cells), so each pass becomes adjoint-then-forward over all
    cells, not one chunk at a time.
- **Chunk builder, remaining work:** the scatter-add kernel is done (see
  section 2). Left to do:
  - fuse |·|, centring and scaling into the kernel, so there are no R
    temporaries;
  - OpenMP inside a worker for `num_cores = 1` runs;
  - a gather path for BPCells that avoids densifying.
  - low-level tuning of `agf_build_dense` (measured 2026-12-08; details
    below). Not yet applied.

**Chunk builder: low-level tuning (measured 2026-12-08)**

*Headlines*
- **Don't hand-write assembly or AVX-512 intrinsics.** In a benchmark, an
  AVX-512 gather/scatter version took about 1.1× the time of the plain C++
  loop, and its fused multiply-add breaks the bitwise match with the R path.
- **Two cheap wins, if wanted later:**
  1. **One pass for re and im.** `Cre` and `Cim` share their sparsity
     pattern, so walk each neighbour's column of X once and update both
     accumulators. This was 1.15–1.3× faster than the current two passes,
     bitwise identical.
  2. **Compile the kernel at `-O3` with `-ffp-contract=off`.** With
     `-march=native` added, the unchanged kernel ran about 1.5× faster than
     R's default `-O2` build.

*Details*
- **Why assembly can't help much.** Almost all of the time goes on the
  scatter-add `out[Xi[s]] += w * Xx[s]`. It writes to scattered rows, so
  memory access sets the speed, not the arithmetic code.
- **The current build is scalar.** R compiles with `-O2` and no `-march`.
  In `agf_chunk.o`, 5 of about 500 instructions in `agf_build_dense` use
  vector registers.
- **Why AVX-512 lost.** Gather/scatter is safe here because the rows within
  one X column are distinct. But on this CPU (AMD EPYC 9R45, Zen 5,
  4 vCPUs) those instructions are slow enough to cost more than they save.
- **Benchmark.** Synthetic data: 4,000-cell chunk, 15 neighbours in W0,
  30 in C. Seconds, best of 3, one thread:

  | Build | Variant | g=2000, 200 nnz/cell | g=20000, 1500 nnz/cell |
  |---|---|---|---|
  | `-O2` (R default) | current | 0.048 | 0.467 |
  | `-O3 -march=native -ffp-contract=off` | current | 0.033 | 0.285 |
  | same | fused re+im | 0.027 | 0.241 |
  | same | fused + AVX-512 | 0.037 | 0.318 |

  - The 4-thread timings varied by up to 2× between runs on 4 vCPUs, so
    they are not used.
  - "Bitwise identical" means the outputs matched the current kernel built
    with the same flags. I did not compare outputs across different flags.
  - Source: `notes/bench_chunk_builder.cpp`. Build and run:
    `g++ -O3 -march=native -ffp-contract=off -fopenmp bench_chunk_builder.cpp && ./a.out 20000 1500`
    (arguments: g, nonzeros per cell).
- **Caveats before applying:**
  - `-ffp-contract=off` is required. Without it, `-march=native` turns
    `y + w*x` into FMA instructions, which round differently, so the
    results no longer match R bitwise.
  - `-march=native` makes the build specific to the build machine. Put it
    only in a personal `~/.R/Makevars`, never in the package `Makevars`. For
    a portable gain, apply `-O3` to these functions with a GCC attribute.
  - The fused pass needs `Cre` and `Cim` to have identical patterns
    (`@i`, `@p`). Both come from the same neighbour pairs in
    `.agfWeightMats`, but `Matrix` could drop an exact zero from only one of
    them. Check the patterns at run time and fall back to two passes if they
    differ.
  - Check the results against the R path on real data before relying on
    them; the benchmark used synthetic data.
- **Multiple λ in one sweep:** chunks are λ-independent; only the block weights
  change.

### Phase 4b: splitting the feature dimension (added 2026-12-06)

**Headlines**
- **Chunking over features as well as cells is possible and exact.** Each
  gene contributes its own three rows of Z (own, H0, H1). Each row depends
  only on that gene's expression in the cell and its neighbours; the AGF's
  modulus is per gene too. So Z can be built one block of genes at a time.
- **For rsvd: don't.**
  - It doubles the build cost per pass.
  - It saves memory that a smaller cell chunk saves for free.
  - rsvd's real problem is convergence (16–32 iterations on
    whole-transcriptome data; see `results/summary-sparse-blocks.md`). Block
    Krylov (above) addresses that; feature splitting doesn't.
- **For gram: worth doing** on whole-transcriptome inputs. There each worker
  holds the full F × F matrix G: 21–29 GB at F = 52–61k, so only 2–3
  workers fit on 123 GB.
  - Do option A first: one shared G, multi-threaded BLAS, and an OpenMP
    chunk builder.
  - Option B, tiles of G owned by different workers, is the alternative.

**Details**

*Why feature splitting doubles rsvd's build cost.* A pass computes
Y = Z(ZᵀQ), with Q of size F × ℓ. For a cell chunk J, with Z_J its F × c
columns of Z:
1. W = Z_Jᵀ Q (c × ℓ). With feature blocks b, this is
   W = Σ_b Z_{b,J}ᵀ Q_b, so every block must be seen before W is complete.
2. Then Y_b += Z_{b,J} W needs every block again.
3. So you either keep all blocks of the chunk in memory, which is all of
   Z_J and defeats the purpose, or build each block twice.

*Why a smaller cell chunk is the free alternative.*
- Per-worker memory is dominated by about five dense F × c buffers.
- Example: F = 60,000 and c = 2,000 give about 1 GB per buffer, so about
  5 GB in all.
- Halving c halves that, with no rebuilding.
- Below about 500 cells per chunk, efficiency starts to drop: per-chunk
  overhead, re-reading neighbours at chunk borders, smaller BLAS calls. But
  F = 60,000 at c = 500 is only about 1.2 GB per worker.

*Gram, option A (one shared G): try first.*
- Run one process holding a single F × F matrix, using multi-threaded BLAS
  (e.g. OpenBLAS with 16 threads).
- Already measured on Xenium 1M with dense blocks: 8 workers × 1 thread
  509 s, 4 × 4 563 s. So threads can replace workers for the multiply.
- **The catch:** the chunk builder is single-threaded per process, so with
  one process the build becomes the bottleneck. Option A therefore depends on
  the "OpenMP inside a worker" item above.
- Memory: F² × 8 bytes once (21–29 GB), plus chunk buffers.
- **What to measure:** on a Visium HD or MOSTA crop scaled to about 1M
  cells, compare one process with 16 BLAS and 16 OpenMP threads against
  today's 2–3 workers. Report wall time and peak memory.

*Gram, option B (tiled G): the alternative.*
- Split the features into blocks 1…k. Tile (a, b) of G is
  Σ_J Z_{a,J} Z_{b,J}ᵀ.
- Each worker owns some tiles and holds about F² / workers instead of F².
- **The cost:** a worker needs feature blocks a and b of every cell chunk,
  so blocks are built several times across workers, which means more total
  build work than option A.
- The eigensolve still needs all of G in one process at the end (one copy).

## 6. Reporting back

- Write `dev/agf-chunked/results/summary.md`:
  - what was run (machine, data, versions);
  - one table per phase;
  - the recommended defaults;
  - the planner's validated statement;
  - open problems.
- Commit the CSVs (small) and the summary, not data, to `feat-agf-rsvd`, and
  push to `fork`.
- Tell Vipul plainly what was found, including anything that didn't work.

## 7. Before any PR to upstream

- Decide whether `dev/` stays (it's in `.Rbuildignore`) or is dropped from the
  PR.
- Run `R CMD check`.
- Rebuild the docs only for files touched (see the roxygen note above).
- Add a NEWS entry.
- Joseph should review the API: `agf_control` and `planBanksyAGF` naming.
