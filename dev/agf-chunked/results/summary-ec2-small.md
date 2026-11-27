# EC2 small box (`banksy`, r8a.large): readiness checks and first real-data runs

Date: 2026-11-27. Branch `feat-agf-rsvd` at `a5ed331`, plus one uncommitted
fix to `dev/agf-chunked/R/prep_external.R` (below).

## Headlines

- **The box is ready for the scale runs.**
  - OpenBLAS is active.
  - The package builds with no laptop workarounds.
  - All 53 tests pass, including all 22 in `test-agf-chunked.R`.
- **All plumbing checks pass**, including the **BPCells backend**, which runs
  here for the first time.
  - That's 6 of 6 configurations.
  - Worst sin θ is 3.3e-8 against a threshold of 1e-6, and kNN Jaccard is 1.
- **`prep_external.R` now works on both kinds of real data.**
  - The AnnData path needed one fix. Allen h5ad files store `X` dense and
    compressed, and BPCells reads them about 1,000× slower than rhdf5 does.
  - With the fix, converting Zhuang-ABCA-4 takes 53 s instead of about
    35 min.
  - The Xenium path needed only one extra R package, R.utils.
- **Gram vs. rsvd with a fast BLAS:**
  - On DLPFC (2,000 genes), exact gram costs 1.09× the time of rsvd with
    `n_iter=8`. On the laptop it was 1.68×.
  - On ABCA-4 (1,122 genes), gram takes 0.63× the time of rsvd with
    `n_iter=4`, so it is faster outright.
  - On Xenium Prime (5,000 genes), gram takes 2.5× the time of rsvd with
    `n_iter=4`.
- **`planBanksyAGF()` underestimates peak memory by 15–23% of its own
  estimate** on every real run. Plan with about 1.25× its figure until
  Phase 2 refits the constants.

## Details

### 1. Machine and versions

| item | value |
|---|---|
| instance | r8a.large, AMD EPYC 9R45, 2 cores (1 thread per core), 15 GB RAM, no swap, 290 GB disk |
| OS | Ubuntu 24.04, us-west-2 |
| R | 4.6.2, via r2u apt binaries |
| BLAS | `/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3` (OpenBLAS 0.3.26, pthread) |
| LAPACK | `libopenblasp-r0.3.26.so` (LAPACK 3.12.0) |
| compiler | g++ 13.3.0; R's default C++ standard here is gnu++20 |
| packages | igraph 2.3.4, BPCells 0.3.1, Matrix 1.7.6, SpatialExperiment 1.24.0, Rcpp 1.1.2, data.table 1.18.6.1, dbscan 1.3.0, rhdf5 2.58.0 |

Installed this session, beyond cheatsheet §8–9:
- `hdf5-tools` (apt), for `h5ls`, to inspect h5ad files;
- `r-bioc-rhdf5`, for the dense-h5ad fast path;
- `r-cran-r.utils`, which `data.table::fread` needs to read `cells.csv.gz`.

These should be added to cheatsheet §9.2.

### 2. Build and tests

- `R CMD INSTALL .` worked as-is.
- **None of the laptop workarounds were needed:**
  - no scratch build;
  - no Makevars: R's default `-std=gnu++20` covers `banksy_lazy.cpp`;
  - no igraph patch: igraph 2.3.4 exports `as_undirected`.
- `devtools::test(filter = "agf-chunked|lazy|reduction")`: FAIL 0, WARN 0,
  SKIP 0, PASS 53, in 53 s.
  - `test-agf-chunked.R` alone has 22 expectations, all passing.

### 3. Plumbing checks: tiled exact copies (PLAN.md Phase 3a)

- **Setup:**
  - DLPFC 151673, 500 HVGs;
  - 4 identical copies (`noise=none`, `layout=separate`), 14,556 spots;
  - `num_cores=2`, `chunk_size=2000`, `OPENBLAS_NUM_THREADS=1`;
  - otherwise the defaults: λ = 0.2, npcs = 20, `n_iter=4`.
- **Pass criteria:** worst-copy sin θ ≤ 1e-6 and kNN Jaccard ≥ 0.999.
- Raw rows are in `ec2small_copies.csv`.

| backend | method | group | worst sin θ (all 20 PCs) | worst kNN Jaccard | min \|cor\| top 5 | big-run time (s) | result |
|---|---|---|---|---|---|---|---|
| dgCMatrix | gram | FALSE | 2.98e-8 | 1 | 1.00000000 | 9.2 | PASS |
| dgCMatrix | gram | TRUE | 2.98e-8 | 1 | 1.00000000 | 11.3 | PASS |
| dgCMatrix | rsvd | FALSE | 3.33e-8 | 1 | 1.00000000 | 19.4 | PASS |
| dgCMatrix | rsvd | TRUE | 2.98e-8 | 1 | 1.00000000 | 18.6 | PASS |
| **BPCells** | rsvd | FALSE | 3.33e-8 | 1 | 1.00000000 | 26.7 | PASS |
| **BPCells** | rsvd | TRUE | 2.98e-8 | 1 | 1.00000000 | 31.6 | PASS |

- **BPCells gives the same sin θ per copy as the in-memory matrix**, to every
  digit shown, for both groupings. So the generic chunk-builder path
  (densify the neighbour slice, then dense × sparse) is correct.
- **BPCells costs 1.4–1.7× the in-memory time** at this size. That's
  expected: in-memory matrices use the C++ scatter-add kernel, and BPCells
  goes through the generic path.
- sin θ of about 3e-8 is the rounding floor of the √(1 − σ²) formula, as on
  the laptop, where it was 5e-8 to 9e-8.

### 4. `prep_external.R`: first real runs

#### 4a. AnnData path: Allen Zhuang-ABCA-4 (MERFISH, 3 sagittal sections)

**Files** (public bucket `s3://allen-brain-cell-atlas/`, read with
`--no-sign-request`):
- `expression_matrices/Zhuang-ABCA-4/20230830/Zhuang-ABCA-4-raw.h5ad`
  (61 MB). This is the only release of the matrix.
- `metadata/Zhuang-ABCA-4/20230830/cell_metadata.csv`.
  - The 20241115 release has the same 162,578 rows and columns, plus
    `abc_sample_id`.

**Column check** against the CSV header: `cell_label`, `x`, `y` and
`brain_section_label` all exist.
- `fread` reads the 39-digit `cell_label` as character, so the IDs stay
  exact.
- Coordinates are in mm (x 2.8–13.7). `stagger_units` is unit-agnostic, so
  this is fine.

**Orientation:** BPCells returns genes × cells (1,122 × 215,278), so no
transpose message appears.
- 162,578 of the 215,278 cells have metadata, and only those are kept.
- The other 52,700 are presumably QC failures.

**Bug fixed: a dense h5ad `X` is read pathologically slowly.**
1. In this file `X` is a dense HDF5 dataset, not a sparse group: 215,278 ×
   1,122 floats, gzip level 1, in chunks of 1,682 cells × 18 genes.
2. BPCells reads a dense `X` one cell at a time.
3. One cell's row spans 63 chunks (1,122 / 18), about 7.6 MB. That's more
   than HDF5's default 1 MB chunk cache.
4. So each chunk is decompressed again for every one of its 1,682 cells.
5. Measured: about 25 s per 2,000 cells, whether indexed by name or by
   position. The full conversion was still running after 19 CPU-minutes; it
   would have taken about 35 min.
6. **Fix:**
   - `h5ad_x_is_dense()` checks whether `X` is a dataset.
   - If it is, `read_h5ad_dense()` reads the kept cells with
     `rhdf5::h5read` in blocks of 50,000 cells. Each block is at most about
     450 MB dense at 1,122 genes.
   - Each block is converted to a dgCMatrix, and the blocks are bound
     together.
   - A sparse `X`, or a missing rhdf5, keeps the BPCells path. A missing
     rhdf5 also gives a warning.
7. **Result:** reading the whole `X` takes 1.7 s. The full conversion takes
   53 s, with peak RSS 2.4 GB.
8. **Verified:**
   - rhdf5 gives the same cell and gene order as BPCells' dimnames;
   - the counts equal BPCells' exactly (maximum difference 0) on 2,000
     random cells;
   - every cell's `sample` equals `brain_section_label` in the metadata.
9. **Why it matters for scale:** at the measured rate, Zhuang-ABCA-1
   (about 2.8M cells) would have taken about 10 hours through BPCells.

**Output:** `~/data/abca4/abca4.rds`
- 162,578 cells × 1,122 genes, with 16.2M nonzeros (8.9% of entries);
- sections .001, .002 and .003 have 32,528, 50,053 and 79,997 cells;
- the default `n_hvg=2000` keeps all 1,122 genes.

#### 4b. Xenium path: 10x Xenium Prime, fresh-frozen mouse brain (coronal)

**Files:** two per-file downloads, with no browser or form needed. Base URL
`https://cf.10xgenomics.com/samples/xenium/3.0.0/Xenium_Prime_Mouse_Brain_Coronal_FF/Xenium_Prime_Mouse_Brain_Coronal_FF_`:
- `…cell_feature_matrix.h5` (54 MB);
- `…cells.csv.gz` (4 MB).

The `…outs.zip` bundle (13.3 GB) was not downloaded.

**Results:**
- The script needed no code change. Only R.utils was missing.
- 63,173 cells × 5,006 "Gene Expression" features, 44.0M nonzeros.
- `n_hvg=5000` keeps 5,000 genes.
- 11 cells with zero counts are dropped, leaving 63,162 cells.
- Time 39 s, peak RSS 3.2 GB.
- Output: `~/data/xenium_prime_mbrain/xenium_prime_mbrain.rds`.

### 5. Benchmarks on the converted data

**Settings:**
- `bench_scale.R` defaults: λ = 0.2, `k_geom` = 15/30, npcs = 20,
  `n_iter=4`, oversample 10;
- `OPENBLAS_NUM_THREADS=1`;
- each run under `memwatch.sh`, which reports peak PSS summed over the master
  and its workers.

"Planned" is `planBanksyAGF()`'s `peak_gb` for that run's settings. The time
columns are wall-clock seconds; t_total excludes loading the data.

| data | cells × genes | group | method | cores | chunk | passes | t_total | t_neighbors | t_stats | median pass | peak (GB) | planned (GB) | peak ÷ planned |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ABCA-4 | 162,578 × 1,122 | TRUE (3) | rsvd | 2 | 14,854 | 7 | 113.1 | 21.2 | 14.3 | 12.8 | 9.07 | 7.38 | 1.23 |
| ABCA-4 | 162,578 × 1,122 | TRUE (3) | gram | 2 | 14,854 | 3 | 71.6 | 21.1 | 13.5 | 17.4 | 8.93 | 7.74 | 1.15 |
| Xenium Prime | 63,162 × 5,000 | FALSE | rsvd | 2 | 3,333 | 6 | 105.7 | 7.4 | 22.2 | 15.2 | 9.21 | 7.99 | 1.15 |
| Xenium Prime | 63,162 × 5,000 | FALSE | gram | **1** | 2,000 | 3 | 264.2 | 7.3 | 31.3 | 112.5 | 10.07 | 8.59 | 1.17 |

Notes:
- **Xenium uses `group=FALSE`**, not the handoff's `group=TRUE`.
  - It is one tissue section, and Phase 3a pairs one tissue with
    `group = NULL`.
  - With a single sample, grouping would only add one pass.
- **Xenium gram ran with 1 worker, not 2.**
  - With 2 workers the planner predicted 11.6 GB.
  - Applying the 1.15–1.23× underestimate gives a true peak of about
    13.5–14 GB, on a 15 GB box with no swap.
  - With 1 worker it peaked at 10.07 GB.
  - So its time is not directly comparable with the 2-worker rsvd run.
- **Gram and rsvd capture the same variance on ABCA-4:** 0.200777 vs.
  0.200746 of the total, in the top 20 PCs. So rsvd with `n_iter=4` gets
  99.98% of the exact captured variance there.
- **The neighbour search is a large share of the time on ABCA-4:** 19% of
  rsvd's total and 29% of gram's.
  - It is the single-threaded kd-tree, run serially per section.
  - At atlas scale, this cost is worth watching.
- **`chunk_size`:** `bench_scale.R` without `chunk_size=` uses the package's
  derived default (`mem_per_worker_gb = 2`). That gives 14,854 for ABCA-4,
  not the planner's recommended 20,000.

### 6. BLAS sanity timing: DLPFC 151673, 2,000 HVGs, 1 core

| run | laptop (reference BLAS) | EC2 (OpenBLAS) | EC2 speed-up vs. laptop |
|---|---|---|---|
| gram, 3 passes | 32 s | 8.3 s | 3.9× |
| rsvd `n_iter=8`, 10 passes | 19 s | 7.6 s | 2.5× |
| **gram time ÷ rsvd time** | **1.68** | **1.09** | |

- **The ratio** is gram's wall time divided by rsvd's (`n_iter=8`) wall time,
  on the same data, both on 1 core.
- **Gram gains more from the fast BLAS** than rsvd does: 3.9× vs. 2.5× its
  laptop time.
  - Gram's main cost is one dense F × F product (BLAS-3), so its time is
    mostly BLAS time.
  - rsvd's 10 passes each also rebuild the chunks, which is sparse work that
    BLAS doesn't speed up.
- Peak memory for both was 3.48 GB. Most of that is spatialLIBD loading the
  whole 12-sample DLPFC object; the PCA itself is small.
- **Implication for Phase 1, question 5 (should gram be the default?):**
  - Up to about 2,000 genes, gram costs about the same as rsvd with
    `n_iter=8` (1.09× as long on DLPFC), or less (0.63× as long on ABCA-4
    at 1,122 genes).
  - Gram is exact, and rsvd's tail isn't accurate on real data.
  - At 5,000 genes gram costs 2.5× as long (on 1 core) as rsvd with
    `n_iter=4` (on 2 cores), and needs about 1.8 GB per F × F matrix.
  - So **gram looks like the better default up to at least 2,000 genes**,
    and rsvd for 5K panels. The crossover point is still to be measured.

### 7. Surprises

1. **Allen h5ad files store `X` dense**, so BPCells reads them extremely
   slowly (§4a). The other Allen MERFISH files probably use the same layout,
   so check them with `h5ls -v <file>/X`.
2. **The memory planner is 15–23% low on every real run** (§5). Before the
   r8a.4xlarge runs, plan with about 1.25× `planBanksyAGF()`'s `peak_gb`,
   or refit its constants (Phase 2).
3. **With a fast BLAS, gram is competitive or faster** at the gene counts of
   most panels (§6).
4. **An HDF5 file lock** stops a second process from opening an h5ad another
   process holds. Set `HDF5_USE_FILE_LOCKING=FALSE` for read-only access in
   parallel.

### 8. Files

- **Code change:** `dev/agf-chunked/R/prep_external.R`. The dense-h5ad fast
  path adds about 40 lines; the header now records the first runs and the
  extra packages. Not committed.
- **Results** (new, untracked):
  - `ec2small_copies.csv`;
  - `ec2small_bench.csv`;
  - `ec2small_mem.csv`;
  - this file.
- **Data on the box, not in the repo:**
  - `~/data/abca4/` (raw files and `abca4.rds`);
  - `~/data/xenium_prime_mbrain/`;
  - `~/tiles/` (`sep4.rds`, `sep4b.rds` and the `sep4b/` BPCells directory).
- **Run scripts and logs, not in the repo:** `~/runs/` (`run_step4.sh`,
  `run_step5.sh`, `run_step5b.sh` and their logs).
- **Four-layer files** (CLAUDE.md, `personal_notes/knowledge/`, memory,
  skills), local only:
  - EDITED `personal_notes/knowledge/cross_cutting/agf-chunked-pca.md`, to
    add a section on the EC2 first real runs;
  - added the matching row to `personal_notes/changelog.md`.
  - `personal_notes/aws-ec2-cheatsheet.md` is unchanged.
  - The only change to `~/.claude/` is `~/.claude/settings.json`
    (`cleanupPeriodDays: 3650`, so transcripts are kept for 10 years). That
    is not a four-layer file.
