# For Joseph (and his Claude): the chunked AGF (M = 1) PCA work, and how it fits with `feat-scaling`

Written 8 December 2026 by Vipul (with Claude). Vipul (co-author of Banksy)
has built a chunked PCA path for BANKSY with the azimuthal Gabor filter (AGF,
M = 1). This note says where it is, what is tested, and how it connects to
Joseph's spatial tiles. Joseph decides whether and how to use any of it;
nothing here needs to be merged as is.

## Where it is

- **Repo and branch:** `vipulsinghal02/Banksy`, branch `feat-agf-threads`.
  It builds on `feat-agf-rsvd`, which branches from `devel`.
- **Main code:** `R/agf_chunked.R` and `src/agf_chunk.cpp`.
- **Tests:** `tests/testthat/test-agf-chunked.R`. The full test suite passes.
- **Dev material:**
  - `dev/agf-chunked/`, with notes in `PLAN.md` and
    `notes/joseph_feat_scaling.md`, and results and summaries in `results/`;
  - two slide decks in `docs/`, of which `banksy_pca_summary.pdf` is the
    overview.
- **How a user calls it:**
  - It is reached through `runBanksyPCA(..., use_agf = TRUE)` (M = 1). It
    also runs at M = 0 when `agf_control$method` is set.
  - Recommended settings:
    `agf_control = list(method = "gram", num_threads = 16, sparse = FALSE)`.

## What the chunked path does

- **Z is never stored.** The BANKSY matrix Z has F = 3g rows (own
  expression, the weighted neighbour mean H₀, and the AGF modulus |H₁|) and
  one column per cell. It is rebuilt in chunks of cells on each pass.
- **gram (exact):** three passes over the chunks:
  1. per-row statistics, merged across chunks;
  2. G += (scaled Z_J)(scaled Z_J)ᵀ;
  3. scores.

  Between passes 2 and 3, the top eigenvectors are taken from G, an F × F
  matrix.
- **rsvd (randomized subspace iteration):** also available, but its defaults
  (4 iterations) are not accurate enough. After HVG selection it doesn't
  converge even at 16 iterations. We recommend gram.
- **The C++ chunk builder,** `agf_build_dense(...)` in `src/agf_chunk.cpp`:
  - It builds the dense F × |J| block for a chunk J in one call, straight
    from the CSC arrays of X and of the sparse weight matrices W₀, Cre and
    Cim. These are column-indexed by the receiving cell; the AGF complex
    weights are centred per cell.
  - The cells of the chunk are shared across OpenMP threads. The result is
    bitwise identical for any thread count.
  - Companion functions: `agf_dense_rowstats` (two-pass mean and M2, min,
    max) and `agf_scale_cols_by_group`.
  - In R: `.agfWeightMats(knn0, knn1, n)` builds the weights from
    `computeNeighbors` output. `.agfBlocks`, `.agfStatsBlocks`,
    `.agfStatsMerge`, `.agfChunkGram`, `.agfGramFinish` and `.agfTopEigen`
    are the per-pass pieces.
- **`num_threads`:** one process with one G, an OpenMP builder and threaded
  BLAS (`dsyrk`).
  - Forked workers (`num_cores`) each hold their own G. For
    whole-transcriptome F (52–61k), each G is 21–29 GB.
  - OpenMP is not fork-safe, so `num_threads > 1` with `num_cores > 1` falls
    back to one thread per worker.

## What is validated

- **Exact-copy checks:** chunking and parallelism give the same 20 PCs, to
  sin θ ≤ 5e-8, on tiled copies at 5, 10 and 20M cells. The data were ABCA-4,
  Xenium 5K, Visium HD and MOSTA, with and without the AGF.
- **Agreement with `feat-scaling` at M = 0** (`5232809`; 1M cells; ABCA-4 ×7
  and Xenium ×16):
  - His Gram equals ours to sin θ ≤ 1e-7, both per copy and with
    `spatial_tiles = 16`.
  - His Lanczos agrees to ≤ 7e-8 through 15 PCs. PC 20 drifts (2e-5 to
    5e-4) where σ₂₀ ≈ σ₂₁.
  - At M = 0 his code is 2–8× faster than ours.
- **Scale:**
  - 2M whole-transcriptome cells with the AGF (Visium HD ×5, F = 51,639):
    75.6 min and 30.5 GB peak, one process × 16 threads on an r8a.4xlarge
    (16 cores).
  - Our limit is the main process's global neighbour-weight matrices, about
    5 GB per million cells. That caps one 123 GB machine near 22M cells with
    the AGF.
- **Details:** `results/summary-r2M-joseph.md` (comparison with his
  branch), `results/summary-sparse-blocks.md` (rsvd accuracy) and
  `results/summary-optA.md` (threads).

## The link to his tiles: prototype, exact

- **Code:** `dev/agf-chunked/R/merge/`.
  - `tile_plan_joseph.R` runs under his package. It calls
    `.spatial_tile_plan(coords, tiles, k = 30)` and `banksy_tile_remap`, and
    saves each tile's core and core-plus-halo read set.
  - `bench_merge.R` runs under ours. For each tile it:
    1. reads `X[, read]` (from memory or BPCells);
    2. builds the weights from the tile's own coordinates and keeps only the
       core columns;
    3. runs our builder on the core columns.

    The weights are built once, in parallel, and cached to disk. Statistics
    are merged across tiles, then G, eigenvectors and scores are computed as
    in our path.
- **Why it is exact:** his halo guarantees that every core cell's 30 nearest
  neighbours are inside the read set. Our weights (kNN_median, and the AGF
  angles) depend only on a cell's own neighbours and coordinates.
- **Results, one tissue, M = 1:**
  - three 20k-cell crops (F = 6,000 to 51,639; 16 and 64 tiles): equal to
    our chunked gram to sin θ ≤ 4.2e-8, kNN overlap 1.0;
  - ABCA-4 ×7 (1.1M cells, 48 tiles): ≤ 6.7e-8; copy check 3.7e-8; 95 s
    against our 172 s.
- **In progress:** ABCA-4 ×123 (20M cells, expression on disk, 800 tiles)
  and Visium HD ×5 (2M, whole transcriptome). These test that memory no
  longer grows with cells. Results will be added to
  `dev/agf-chunked/results/merge_*.csv` and to this note.

## Ways to bring the AGF into `feat-scaling` (his choice)

- **(a) His tiles call our builder,** as in the prototype. His tile plan,
  input–output, scaling and Gram accumulation stay. A tile's Z columns come
  from `agf_build_dense` (all three blocks), and G is accumulated with BLAS
  `dsyrk`, or his CUDA path.
- **(b) Extend his Gram kernels from two row blocks to three.**
  `banksy_gram_accumulate` and `banksy_gram_standardize` handle own and
  neighbour mean. They would add |H₁|, using our C++ for the complex-weighted
  sums and the modulus.
- **Either way:** G is 8F² bytes (21 GB at F = 51,639), independent of cell
  count. Above one machine's memory, G can be split into tiles of feature
  blocks; the design is in `docs/ec2_scale_results.pdf` ("Option B").
- **Happy to help:** port pieces, adjust interfaces, or rerun the exactness
  checks on his branch.
