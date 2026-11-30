# EC2 queue scripts (29–30 November 2026)

The shell scripts that ran the sparse-block measurements on one r8a.4xlarge,
kept for reproducibility. Paths assume tiles in `~/tiles` and the package
with the overflow fix installed in `~/Rlib_fix`.

- `run_v2.sh`: gate check, 20k-cell crops of Visium HD and MOSTA (all
  methods), first 10M confirmations.
- `run_sweep.sh`: rsvd at n_iter 4–32 and oversample 10–40 on the crops,
  against gram.
- `run_v4b.sh`: accuracy-matched rsvd: calibration at 1M, the HVG test
  (`hvg_subset.R`), and the 10M runs with copy checks.
- `run_v5.sh`: gram with dense blocks (`sparse = FALSE`) on the crops, the
  HVG crops and Xenium at 1M and 10M.

Results: `../results/ec2v2_*`, `ec2v4_*`, `ec2v5_*`; summary in
`../results/summary-sparse-blocks.md`.
