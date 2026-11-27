# Simulation and General (J, C) Estimation Reproducibility Package

This package contains the cleaned simulation, analytic approximation, calibration, robustness, empirical analysis, and general `(J, C)` marginal maximum-likelihood estimation code accompanying the manuscript.

## Platform Verification Notice

**The full-scale simulations were executed and verified on Windows 11 (x64, Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, pandas 3.0.1).** A reduced-scale smoke run of studies 02, 03, 04 and 06 was run on Windows, macOS and Linux (GitHub Actions runners, Python 3.12) and agreed with the Windows reference outputs on each platform.

## Directory Layout

- `code/ordinvrisk_sim/`: Core Python package (cumulants, original and skewness-corrected Welch approximations, pooled-variance t Edgeworth approximations, calibration formula `K` and `D_tol`, ordinal data generators, local-dependence and logit/skew-normal extensions, 5-item empirical estimator, and general `(J, C)` estimator with adaptive Gauss-Hermite fallback).
- `code/studies/`: Twelve standalone entry scripts (`study_01_worst_case.py` through `study_12_param_recovery.py`).
- `code/configs/`: Default JSON configuration files (paper settings) and `grids/` containing the sealed condition grids.
- `manifest.json`: SHA-256 manifest of all code and configuration files.

## Requirements

- Python >= 3.12
- `numpy`, `scipy`, `pandas`
- For empirical studies (`study_07` through `study_10`), provide `--data-dir` pointing to the directory containing `bfi.csv` and `bfi_dictionary.csv` (exported from `psychTools` 2.6.4).

## Running a Quick Smoke Check

Run from the `simulation/` directory. The empirical study commands below point `--data-dir` to `../reproduction/data` (the repository directory containing `bfi.csv` and `bfi_dictionary.csv`).

### PowerShell (Windows)

```powershell
python -B code/studies/study_01_worst_case.py --out out/s01 --max-conditions 2 --replications 100
python -B code/studies/study_02_welch_approx.py --out out/s02 --max-conditions 2 --replications 100
python -B code/studies/study_03_calibration.py --out out/s03 --max-conditions 2 --replications 100
python -B code/studies/study_04_pooled_t.py --out out/s04 --max-conditions 2 --replications 100
python -B code/studies/study_05_robustness_link_skew.py --out out/s05 --max-conditions 2 --replications 100
python -B code/studies/study_06_robustness_local_dep.py --out out/s06 --max-conditions 2 --replications 100
python -B code/studies/study_07_bfi_empirical.py --data-dir ../reproduction/data --out out/s07 --max-conditions 2 --replications 100 --n-starts 3
python -B code/studies/study_08_bfi_uncertainty.py --data-dir ../reproduction/data --out out/s08 --max-conditions 1 --replications 1 --n-starts 3
python -B code/studies/study_09_bfi_latent_mean.py --data-dir ../reproduction/data --out out/s09 --max-conditions 1 --n-starts 3
python -B code/studies/study_10_bfi_free_psi.py --data-dir ../reproduction/data --out out/s10 --max-conditions 2 --replications 100 --n-starts 3
python -B code/studies/study_11_plugin_coverage.py --out out/s11 --max-conditions 1 --replications 1 --mc-blocks 1 --n-starts 3
python -B code/studies/study_12_param_recovery.py --out out/s12 --shape-ids 0 --rep-indices 0 --n-starts 3
```

### bash (macOS / Linux — studies 02, 03, 04, and 06 runtime-tested at reduced scale on macOS and Linux in `.github/workflows/cross-platform.yml`; remaining studies statically inspected only)

```bash
python3 -B code/studies/study_01_worst_case.py --out out/s01 --max-conditions 2 --replications 100
python3 -B code/studies/study_02_welch_approx.py --out out/s02 --max-conditions 2 --replications 100
python3 -B code/studies/study_03_calibration.py --out out/s03 --max-conditions 2 --replications 100
python3 -B code/studies/study_04_pooled_t.py --out out/s04 --max-conditions 2 --replications 100
python3 -B code/studies/study_05_robustness_link_skew.py --out out/s05 --max-conditions 2 --replications 100
python3 -B code/studies/study_06_robustness_local_dep.py --out out/s06 --max-conditions 2 --replications 100
python3 -B code/studies/study_07_bfi_empirical.py --data-dir ../reproduction/data --out out/s07 --max-conditions 2 --replications 100 --n-starts 3
python3 -B code/studies/study_08_bfi_uncertainty.py --data-dir ../reproduction/data --out out/s08 --max-conditions 1 --replications 1 --n-starts 3
python3 -B code/studies/study_09_bfi_latent_mean.py --data-dir ../reproduction/data --out out/s09 --max-conditions 1 --n-starts 3
python3 -B code/studies/study_10_bfi_free_psi.py --data-dir ../reproduction/data --out out/s10 --max-conditions 2 --replications 100 --n-starts 3
python3 -B code/studies/study_11_plugin_coverage.py --out out/s11 --max-conditions 1 --replications 1 --mc-blocks 1 --n-starts 3
python3 -B code/studies/study_12_param_recovery.py --out out/s12 --shape-ids 0 --rep-indices 0 --n-starts 3
```

## Full-Scale Paper Runs and Approximate Runtime

Running any script without `--max-conditions`, `--replications`, or `--n-starts` executes the full paper specification defined in its default JSON file under `code/configs/`.

The table below reports observed smoke-test wall-clock times on Windows 11 (12 entry scripts run concurrently on a multi-core workstation) together with rough linear extrapolations to full paper scale. Because smoke runs include Python/SciPy startup overhead and small-scale setup cost, single-core extrapolations are conservative upper-bound estimates.

| Entry Script | Smoke Setting | Smoke Wall (s) | Scale Factor | Extrapolated 1-Core (h) | Extrapolated 20-Core (h) |
|---|---|---:|---:|---:|---:|
| `study_01_worst_case.py` | 2 cond × 100 rep | 10.31 | 10,000 | ~28.6 | ~1.4 |
| `study_02_welch_approx.py` | 2 cond × 100 rep (equal-groups and full-design grids) | 4.31 | 7,500 | ~9.0 | ~0.5 |
| `study_03_calibration.py` | 2 cond × 100 rep | 3.88 | 10,000 | ~10.8 | ~0.5 |
| `study_04_pooled_t.py` | 2 cond × 100 rep | 4.04 | 10,000 | ~11.2 | ~0.6 |
| `study_05_robustness_link_skew.py` | 2 cond × 100 rep × 3 grids | 6.99 | 5,000 | ~9.7 | ~0.5 |
| `study_06_robustness_local_dep.py` | 2 cond × 100 rep × 4 rhos | 3.82 | 5,000 | ~5.3 | ~0.3 |
| `study_07_bfi_empirical.py` | 2 scales × 100 rep, 2 starts | 126.66 | 250 | ~8.8 | ~0.4 |
| `study_08_bfi_uncertainty.py` | 1 scale × 1 boot, 2 starts | 48.64 | 12,500 | ~168.9 | ~8.4 |
| `study_09_bfi_latent_mean.py` | 1 scale, 2 starts | 75.68 | 25 | ~0.5 | ~0.03 |
| `study_10_bfi_free_psi.py` | 2 scales × 100 rep, 2 starts | 54.27 | 250 | ~3.8 | ~0.2 |
| `study_11_plugin_coverage.py` | 1 cond × 1 rep × 1 block, 2 starts | 31.41 | 15,000 | ~130.9 | ~6.5 |
| `study_12_param_recovery.py` | 1 shape × 1 rep, 2 starts | 4.20 | 38,000 | ~44.3 | ~2.2 |

### Full-scale runs

Each entry script under `code/studies/` runs in a single process. To parallelize full-scale runs across multiple CPU cores without modifying any script, launch independent slices in parallel processes writing to separate `--out` directories using the existing command-line options (inspect each script with `--help`):

- **`study_12_param_recovery.py`** directly supports slicing by configuration (`--shape-ids`, comma-separated indices from 0–71, 73, 79, 85, 91 (76 configurations; the original numbering of the 96 planned configurations; see `code/configs/grids/recovery_shapes.json`)) and by replication (`--rep-indices`, comma-separated indices from `0` to `99`). For example, to run shapes `0`–`3` and `4`–`7` concurrently in two processes:

  ```bash
  python3 -B code/studies/study_12_param_recovery.py --out out/s12_part1 --shape-ids 0,1,2,3 --rep-indices 0,1,2,3,4 &
  python3 -B code/studies/study_12_param_recovery.py --out out/s12_part2 --shape-ids 4,5,6,7 --rep-indices 0,1,2,3,4 &
  wait
  ```

  In PowerShell, launch each slice with `Start-Process` or `Start-Job` using the same `--shape-ids`, `--rep-indices`, and distinct `--out` directories.

- **`study_01_worst_case.py` through `study_11_plugin_coverage.py`** accept `--config <PATH>` pointing to a JSON configuration file. Independent studies can be executed concurrently in separate processes, or a study's grid JSON under `code/configs/grids/` can be partitioned into disjoint subset JSON files referenced by per-shard copies of the study config passed to `--config`, each writing to its own `--out` directory.
