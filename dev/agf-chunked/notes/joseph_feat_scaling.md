# Joseph's `feat-scaling` branch: what it does, and the 2^31 limit

Read on 2026-12-06/07 from `prabhakarlab/Banksy@feat-scaling`, head `5232809`
("add spatial tiling for banksy pca", 3 Dec 2026). Fetch it with
`git fetch origin feat-scaling`, where `origin` is prabhakarlab.
Joseph's summary: "implemented analysis in the non-multisample case, by
reducing to the multisample case via splitting the tissue into tiles … banksy
should work on ~100m cells/spots of contiguous tissue". Demo page:
https://jleechung-banksy-spatial-tiles.static.hf.space/index.html (not read).

## Headlines

- **Lazy (Lanczos) PCA already passes the 2^31-nonzero limit for
  multi-sample data.** Expression is held as one dgCMatrix per sample, and
  the C++ operator loops over them. So the limit now applies per sample. His
  NEWS: Lanczos ran on 100M cells with expression on disk.
- **For one contiguous tissue, Lanczos is still limited.** With
  `spatial_tiles`, the tiles are used only for the neighbour search. The
  expression is still converted into one dgCMatrix, which stops above 2^31
  nonzeros: about 3M cells on Xenium 5K. The global weight matrix is also
  capped at n·k < 2^31 entries (about 143M cells at k = 15).
- **Gram PCA with `spatial_tiles` does pass the limit for one tissue.** It
  reads expression one tile at a time (core cells plus a neighbour halo),
  and each tile is checked against 2^31 separately. His NEWS reports CPU
  and GPU timings up to 1.0 billion cells.
- **Everything on his branch is M = 0 only.** The guard "lazy=TRUE only
  supports M=0" is unchanged. Our chunked path is the only one with the
  AGF (M = 1).
- **Extending Lanczos to single tissues looks direct:** feed the existing
  per-group C++ operator per-tile blocks (core plus halo) instead of
  per-sample blocks. Details, section 4.
- **Overlap with our work:**
  - his tiles (core plus halo, exact certified kNN) do the same job as our
    chunk builder's neighbour reads;
  - his Gram duplicates our `gram`, for M = 0 only.
  - Worth agreeing one path with him: his tile and IO infrastructure, plus
    our chunk builder for the AGF rows, with Gram as the exact default.

## Details

### 1. The branch

- 6 commits on 1.9.6 (17 Nov – 3 Dec): grouped lazy PCA on disk; opt-in
  cuSPARSE; experimental BPCells solver; Gram PCA + CUDA device selection;
  faster grouped PCA with scores written to disk; spatial tiling.
  26 files changed, +4,758 lines.
- New code:
  - `R/gram.R`, `src/gram.cpp`;
  - `R/spatial_tiles.R`, `src/spatial_tiles.cpp`;
  - `inst/cuda/gram_cuda.cu`, `inst/cuda/spmm_cusparse.cu`;
  - tests `test-gram.R`, `test-spatial-tiles.R`, and additions to
    `test-lazy.R`.
- New `runBanksyPCA` arguments:
  - `pca_backend = c("cpp", "r", "bpcells", "gram")`;
  - `device = "cpu" | "cuda"`;
  - `spatial_tiles`;
  - `output_dir`, `samples`, `workers`.
- His NEWS benchmarks, all M = 0:
  - CPU: Lanczos faster than Gram at 1–10M cells (2.7× with expression in
    RAM at 10M). But peak RAM at 10M was 189 GiB for Lanczos against
    74 GiB for Gram.
  - Disk-backed Gram on tiled Xenium Prime, 50 PCs, one H200 GPU, 8 CPU
    cores, 160 GiB RAM:
    - 10.2M cells: 174 s on CPU, 131 s on CUDA;
    - 100M cells: 1,182 s on CPU, 882 s on CUDA;
    - 1.0B cells: 10,892 s on CPU, 8,300 s on CUDA.

### 2. Multi-sample Lanczos past 2^31 (`R/lazy.R`, `src/banksy_lazy.cpp`)

1. `.materialize_groups()` converts each sample's columns into its own
   dgCMatrix. With BPCells input this runs in parallel batches.
2. `.banksy_lazy_setup()` stores these as lists (`gcm_slots`), with one
   weight matrix per sample (`w_slots`).
3. The C++ functions take `List gcm_i_list, gcm_p_list, gcm_x_list,
   W_*_list` and loop over the groups, with 64-bit offsets.
4. So the 2^31 limit applies to each sample's matrix, not the total. **But
   every sample is held in RAM at once.**

### 3. Spatial tiles (`R/spatial_tiles.R`)

1. `banksy_tile_plan` (C++) splits the tissue into N rectangular tiles, each
   owning its "core" cells.
2. `.banksy_tile_neighbors` finds each core cell's exact k nearest
   neighbours.
   - It searches the core plus a halo margin, doubling the halo until each
     cell's k-th neighbour is certainly inside the searched box.
   - Exact distance ties fall back to one global `dbscan::kNN` search, so
     results match an untiled run. (We hit the same tie problem on Visium
     grids; see PLAN.md Phase 3a.)
3. **Gram (`.gram_spatial_source`):**
   - Each tile's expression is read as core plus halo (`read_cells`).
   - A per-tile weight matrix (core-plus-halo × core) is written to disk as
     an RDS.
   - Each tile is checked against 2^31 separately.
4. **Lanczos (`.banksy_tiled_weights`):**
   - It builds one global n × n weight matrix, refusing if n·k ≥ 2^31
     ("Use Gram PCA for larger graphs").
   - `runBanksyPCA` then passes it as a single group
     (`group_knn <- list(list(W))`), so `.asDgCMatrix` turns all of the
     expression into one dgCMatrix. That stops above 2^31 nonzeros.
5. Restrictions: `spatial_tiles` needs `group = NULL`, `spatial_mode =
   "kNN_median"` and a single `k_geom`.

### 4. Extending Lanczos to one large tissue (sketch, not implemented)

- **Option 1: tiles as groups.**
  - Expression block t = X[, core_t ∪ halo_t]; weight block W_t =
    (core+halo) × core, as Gram already builds.
  - Forward, per tile:
    - own rows: use core columns only, so halo cells aren't counted twice;
    - H0 rows: X_t (W_t v_core).
  - Adjoint: the mirror image. Halo contributions are added back to their
    home cells.
  - Scaling: one global set of statistics, computed per tile and merged.
  - Cost: halo columns are stored twice (a small fraction). All tiles stay
    in RAM unless the operator streams them.
- **Option 2: plain column blocks, no spatial structure needed.**
  - Split X into column blocks X_b, and W into matching row blocks W_b.
    Then XWv = Σ_b X_b (W_b v), exactly, for any partition.
  - Split W into blocks too, to lift the n·k cap.
  - Locality only matters if blocks are streamed from disk.
  - This is the "blocked lazy operator" listed under "Later" in
    `results/summary-sparse-blocks.md`.

### 5. Relation to our chunked AGF work

- Ours has:
  - the AGF at scale (M = 1);
  - the exact-copy check;
  - the rsvd-vs-gram accuracy study (`results/summary-sparse-blocks.md`).
- His has:
  - GPU paths;
  - certified tile kNN with tie handling;
  - disk-streamed tiles to 1B cells;
  - scores written per sample.
- His "Lanczos faster than Gram" (M = 0) and our "gram faster than
  accuracy-matched rsvd" (M = 1) compare different things. They don't
  conflict.
- Open question for the merge: can our chunk builder supply the AGF rows
  inside his tiled Gram? The tile reads (core plus halo) already give the
  builder what it needs.
