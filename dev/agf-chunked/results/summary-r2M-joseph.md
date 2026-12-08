# 2M-cell gram run, and Joseph's `feat-scaling` against our chunked path

Run on 7 December 2026, r8a.4xlarge (AMD EPYC 9R45, 16 cores, 123 GB).
Ours: `feat-agf-threads` at `d2c6f05` (C++ chunk builder and row statistics).
His: `prabhakarlab/Banksy@feat-scaling` at `5232809`, installed separately.
Scripts: `../ec2_queues/run_2M.sh`, `run_joseph.sh`.

## Headlines

- **Gram at M = 1 scales to 2M cells in 75.6 min, with a 30.5 GB peak**
  (one process × 16 threads, whole transcriptome, F = 51,639).
  - Against the 20k crop: 98× the cells, +6 GB of memory. Memory is set by
    the F×F matrix G (~21 GB), not by the number of cells.
  - Time per 500-cell chunk was 0.94 s at 2M, against 2.4 s on the crop. So
    the crop overstates the per-cell cost. The cause is not known.
- **rsvd on the crop, new code:** 69 s against gram's 106 s, i.e. rsvd takes
  0.65× the time of gram (16 iterations, oversample 40, 16 workers).
  - kNN overlap 0.976. Clustering ARI 0.71, above the 0.66 between two gram
    clusterings with different seeds.
  - The 2M rsvd run was skipped, to finish before a meeting. Extrapolating
    the crop's ~3.4 s per pass gives ~1.7 h at 2M, against gram's 1.26 h.
    Untested.
- **Joseph's Gram equals ours:** sin θ ≤ 1e-7 at 5–20 PCs, per copy and as
  one tiled tissue (ABCA-4 ×7 and Xenium ×16, 1M cells, M = 0).
- **His Lanczos equals ours through 15 PCs** (sin θ ≤ 7e-8). At 20 PCs it is
  2e-5 (ABCA) and 5e-4 (Xenium): the tail of a flat spectrum.
- **At M = 0 his code is 2–8× faster than ours** (one tissue, 1M cells):

  | Data | His Lanczos | His Gram | Our gram |
  |---|---|---|---|
  | ABCA-4 ×7 (in memory) | 13 s | 14 s | 115 s |
  | Xenium ×16 (on disk) | 29 s | 95 s | 197 s |

- **His tiled Gram at 10M** (Xenium ×158, one tissue, 64 tiles, past 2^31
  nonzeros): 1,397 s, 8 GB peak.
- **What follows:** Joseph's path for M = 0. Our gram for M = 1, the AGF,
  which his branch does not have. Merge: our C++ AGF chunk builder inside his
  tiled Gram.

## Details

### 2M run (`r2M_bench.csv`, `r2M_mem.csv`)

| Run | Cells | Total | Gram pass | Chunks | Peak (master) |
|---|---|---|---|---|---|
| Crop | 20,000 | 106 s | 97 s | 40 | 24.4 GB |
| 2M (5 copies) | 1,967,715 | 4,534 s | 3,710 s | 3,936 | 30.5 GB |

- 2M breakdown:
  - neighbours: 63 s;
  - statistics: 317 s;
  - gram: 3,710 s;
  - embedding: 429 s (rebuilds every chunk).
- Gram cost per chunk is the same dense rank-500 update of G (sparse = FALSE),
  ~0.67 TFLOP. At 2M that is ~0.7 TFLOP/s, about half of peak.

### Agreement (`joseph_equality.txt`; sin θ at k = 5, 10, 15, 20)

- In the table below, "his" is Joseph's package and "ours" is our gram:

  | Comparison | k = 5 | 10 | 15 | 20 |
  |---|---|---|---|---|
  | ABCA his Gram (per copy) vs ours | 4e-8 | 5e-8 | 4e-8 | 6e-8 |
  | ABCA his Lanczos (per copy) vs ours | 2e-8 | 3e-8 | 3e-8 | 1e-6 |
  | ABCA his Gram (tiles) vs ours (one tissue) | 0 | 3e-8 | 2e-8 | 5e-8 |
  | ABCA his Lanczos (tiles) vs ours (one tissue) | 3e-8 | 5e-8 | 6e-8 | 2e-5 |
  | Xenium his Gram (per copy) vs ours | 5e-8 | 6e-8 | 6e-8 | 6e-8 |
  | Xenium his Lanczos (per copy) vs ours | 7e-8 | 6e-8 | 5e-8 | 5e-4 |
  | Xenium his Gram (tiles) vs ours (one tissue) | 9e-8 | 9e-8 | 7e-8 | 7e-8 |
  | Xenium his Lanczos (tiles) vs ours (one tissue) | 7e-8 | 6e-8 | 7e-8 | 5e-4 |

- **10M check:** his tiled one-tissue Gram was compared with our saved
  per-copy gram. The result was 0.008–0.016.
  - This is not an error.
  - Our own per-copy and one-tissue runs on Xenium ×16 differ by the same
    amount: 0.007–0.015.
  - One tissue and per copy are slightly different problems, even for exact
    copies. A like-for-like check at 10M needs our one-tissue gram at 10M,
    which was not run.

### Timings and memory (`joseph_bench.csv`, `joseph_ours_bench.csv`, `joseph_mem.csv`)

- **Timings** exclude loading, which took 8 s for ABCA, 21 s for Xenium ×16
  and 31 s for 10M.
- **Peak memory** (PSS, including children):

  | Run | ABCA | Xenium ×16 |
  |---|---|---|
  | his Lanczos, per copy | 12.6 GB | 20.1 GB |
  | his Gram, per copy | 3.5 GB | 14.7 GB |
  | his tiles, Lanczos and Gram | 2.9–3.6 GB | 10.6–14.4 GB |
  | ours | 4.2 GB | 29.2 GB (8 workers) |

- His 10M tiled Gram: 8.0 GB.
- Our November per-copy 10M gram (2,638 s, 15 workers) ran on a different
  machine and is not comparable.
- Settings:
  - ours: num_cores 1 × num_threads 16 for ABCA; num_cores 8 for Xenium
    (on disk, R path).
  - his: num_cores 16, workers 1, `spatial_tiles = 16` (64 at 10M).
