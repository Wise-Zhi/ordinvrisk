# Simulation and General (J, C) Estimation Reproducibility Package

This package contains the simulation, analytic approximation, calibration, robustness, empirical analysis, and general `(J, C)` marginal maximum-likelihood estimation code accompanying the manuscript.

## Platform Verification Notice

The full-scale studies ran on Windows 11 (x64, Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, pandas 3.0.1). The workflow runs studies 02, 03, 04, 06, and 13–19 at reduced scale on Windows, macOS, and Linux (study 19 with the R backend). Both compiled risk interfaces passed fixed-point checks on all three platforms. Study 14 is checked for completion. The remaining smoke outputs are compared with the Windows references using the tolerances documented in the root README.

## Directory Layout

- `code/ordinvrisk_sim/`: Core Python package (cumulants, original and skewness-corrected Welch approximations, pooled-variance t Edgeworth approximations, calibration formula `K` and `D_tol`, ordinal data generators, local-dependence and logit/skew-normal extensions, 5-item empirical estimator, and general `(J, C)` estimator with adaptive Gauss-Hermite fallback).
- `code/studies/`: Entry scripts for studies 01–12 and the seven studies listed below.
- `code/R/` and `code/cpp/`: R study drivers and the compilable risk core for study 19.
- `code/configs/`: Default JSON configuration files (paper settings) and `grids/` containing the sealed condition grids.
- `reference_windows_smoke/`: Windows references for the reduced-scale commands.
- `manifest.json`: SHA-256 inventory of the simulation directory, excluding the manifest itself.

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

### bash (macOS / Linux — studies 02, 03, 04, 06 and 13–19 runtime-tested at reduced scale on macOS and Linux in `.github/workflows/cross-platform.yml`; the remaining studies were not run on macOS or Linux)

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

## Studies 13–19

Run from the `simulation/` directory with Python 3.12 and the packages listed above. Studies 15, 17, 18 and 19 also require R 4.6.2, lavaan 0.7-3 and Rscript on PATH. Install the bundled ordinvrisk R package before running studies 18 and 19. The commands use a fresh output directory. Select a new directory before repeating them.

| Study | Simulation |
|---|---|
| 13 | Group-specific loadings and thresholds |
| 14 | Calibration error decomposition and timing |
| 15 | Multigroup WLSMV invariance and difficult conditions |
| 16 | Failure diagnostics and independence conditions |
| 17 | Alternative agreeableness measurement models |
| 18 | lavaan WLSMV plug-in risk and interval coverage |
| 19 | Comparison of three interval methods |

### Studies 13–19 in PowerShell (Windows)

```powershell
$env:SMOKE_OUT = 'out/new-smoke'
python -B code/studies/study_13_group_noninvariance.py --out "$env:SMOKE_OUT/s13" --max-conditions 1 --replications 4
python -B code/studies/study_14_calibration_decomposition.py --out "$env:SMOKE_OUT/s14" --max-conditions 1 --replications 4 --timing-measurements 1
python -B code/studies/study_15_multigroup_invariance.py --out "$env:SMOKE_OUT/s15" --max-conditions 1 --replications 4
python -B code/studies/study_16_failure_diagnostics.py --out "$env:SMOKE_OUT/s16" --max-conditions 1 --replications 4
python -B code/studies/study_17_agreeableness_alternative_models.py --out "$env:SMOKE_OUT/s17" --smoke --replications 4
python -B code/studies/study_18_lavaan_plugin_coverage.py --out "$env:SMOKE_OUT/s18" --max-conditions 1 --replications 1
python -B code/studies/study_19_interval_comparison.py --out "$env:SMOKE_OUT/s19" --start-condition 1 --max-conditions 1 --replications 1
```

### Studies 13–19 in bash (macOS and Linux)

```bash
export SMOKE_OUT=out/new-smoke
python3 -B code/studies/study_13_group_noninvariance.py --out "$SMOKE_OUT/s13" --max-conditions 1 --replications 4
python3 -B code/studies/study_14_calibration_decomposition.py --out "$SMOKE_OUT/s14" --max-conditions 1 --replications 4 --timing-measurements 1
python3 -B code/studies/study_15_multigroup_invariance.py --out "$SMOKE_OUT/s15" --max-conditions 1 --replications 4
python3 -B code/studies/study_16_failure_diagnostics.py --out "$SMOKE_OUT/s16" --max-conditions 1 --replications 4
python3 -B code/studies/study_17_agreeableness_alternative_models.py --out "$SMOKE_OUT/s17" --smoke --replications 4
python3 -B code/studies/study_18_lavaan_plugin_coverage.py --out "$SMOKE_OUT/s18" --max-conditions 1 --replications 1
python3 -B code/studies/study_19_interval_comparison.py --out "$SMOKE_OUT/s19" --start-condition 1 --max-conditions 1 --replications 1
```

### Optional compiled risk backend for study 19

Study 19 defaults to the Python and R reference implementations. `--risk-backend cpp` selects the compiled evaluator. Use `--r-library` for the WLSMV conditions and `--c-library` for the likelihood conditions. The latter also require the corresponding fitting checkpoints through `--likelihood-inputs`. Invoking the R driver directly uses `r` or `cpp` as its fourth positional argument, followed by the shared-library path for `cpp`.

The builder uses C++17, `-O2`, `-fno-fast-math` and `-ffp-contract=off`, and calls `R CMD SHLIB` for the R interface. It writes the C interface as `.dll` on Windows, `.dylib` on macOS and `.so` on Linux. The R interface uses `.dll` on Windows and `.so` on macOS and Linux. The Python loader records which normal CDF implementation was used. It uses the SciPy C entry point when it is available and the core's implementation otherwise.

From `simulation/`, after putting R, Rscript, and a compatible C++ toolchain on `PATH`, run these commands. On Windows, use the Rtools45 toolchain and its `make`.

```powershell
python -B code/cpp/build_risk_core.py --out out/risk-core --cxx g++
python -B code/studies/study_19_interval_comparison.py --out out/s19-cpp --start-condition 1 --max-conditions 1 --replications 1 --risk-backend cpp --r-library out/risk-core/ordinvrisk_core_r.dll
```

```bash
python3 -B code/cpp/build_risk_core.py --out out/risk-core
python3 -B code/studies/study_19_interval_comparison.py --out out/s19-cpp --start-condition 1 --max-conditions 1 --replications 1 --risk-backend cpp --r-library out/risk-core/ordinvrisk_core_r.so
```

## Full-Scale Paper Runs and Approximate Runtime

For studies 01–12, the default JSON files under `code/configs/` give the full paper settings. For the newer studies, see the entry point's `--help` and default configuration before selecting full-size ranges. Study 19 defaults to the first eight conditions. Its full design also includes six likelihood conditions, which require the saved fitting inputs.
The archive at `../reproduction/results/bfi/interval_comparison_likelihood_checkpoints.json.gz` supplies the fits for conditions 8 through 13. Study 19 reads it directly. To regenerate the fits and replay those six conditions with the compiled evaluator used for the archived tables, run the following commands from `simulation/`. Study 11 can skip the separate Monte Carlo risk calculation when exporting fits.

PowerShell

```powershell
python -B code/cpp/build_risk_core.py --interface c --cxx g++ --out out/risk-core
python -B code/studies/study_11_plugin_coverage.py --out out/s11 --mc-blocks 0 --export-checkpoints out/s11/fits.json
python -B code/studies/study_19_interval_comparison.py --out out/s19-ml --start-condition 8 --max-conditions 6 --likelihood-inputs out/s11/fits.json --risk-backend cpp --c-library out/risk-core/ordinvrisk_core_c.dll
```

bash (Linux)

```bash
python3 -B code/cpp/build_risk_core.py --interface c --out out/risk-core
python3 -B code/studies/study_11_plugin_coverage.py --out out/s11 --mc-blocks 0 --export-checkpoints out/s11/fits.json
python3 -B code/studies/study_19_interval_comparison.py --out out/s19-ml --start-condition 8 --max-conditions 6 --likelihood-inputs out/s11/fits.json --risk-backend cpp --c-library out/risk-core/ordinvrisk_core_c.so
```

The timings below are for full-scale runs on a Windows workstation with 20 logical processors and the listed process counts. The standalone scripts can take longer.

| Study | Approximate full-size Windows wall time | CPU and process count |
|---|---:|---|
| 13 | 39 min | 10.1 CPU h, 18 workers |
| 15 | 13 min for the WLSMV and difficult-condition workflow | 494 CPU s across the three difficult-condition batches, up to 16 workers |
| 16 | 4 min of active batch time | 1,485 simulation CPU s including smoke, up to 16 workers |
| 18 | 23 min | 5.9 total CPU h, 20 workers |
| 19 | 3.75 h with the compiled core | 56.0 calculation CPU h, 20 workers |

Use the compiled core for the full 7,000-replication run of study 19. The source run projected 19–23 hours for the pure-language paths and used the compiled core to stay within its 12-hour compute limit.

The table below reports observed smoke-test wall-clock times on Windows 11 (12 entry scripts run concurrently on a multi-core workstation) together with rough linear extrapolations to full paper scale. Because smoke runs include Python/SciPy startup overhead and small-scale setup cost, single-core extrapolations are conservative upper-bound estimates.

| Entry Script | Smoke Setting | Smoke Wall (s), 12 studies concurrent | Scale Factor | Extrapolated 1-Core (h) | Extrapolated 20-Core (h) |
|---|---|---:|---:|---:|---:|
| `study_01_worst_case.py` | 2 cond × 100 rep | 10.70 | 10,000 | ~29.73 | ~1.49 |
| `study_02_welch_approx.py` | 2 cond × 100 rep (equal-groups and full-design grids) | 4.55 | 7,500 | ~9.49 | ~0.47 |
| `study_03_calibration.py` | 2 cond × 100 rep | 4.12 | 10,000 | ~11.45 | ~0.57 |
| `study_04_pooled_t.py` | 2 cond × 100 rep | 4.17 | 10,000 | ~11.57 | ~0.58 |
| `study_05_robustness_link_skew.py` | 2 cond × 100 rep × 3 grids | 7.57 | 5,000 | ~10.51 | ~0.53 |
| `study_06_robustness_local_dep.py` | 2 cond × 100 rep × 4 rhos | 3.96 | 5,000 | ~5.50 | ~0.28 |
| `study_07_bfi_empirical.py` | 2 scales × 100 rep, 3 starts | 117.83 | 250 | ~8.18 | ~0.41 |
| `study_08_bfi_uncertainty.py` | 1 scale × 1 boot, 3 starts | 47.68 | 8,333.33 | ~110.36 | ~5.52 |
| `study_09_bfi_latent_mean.py` | 1 scale, 3 starts | 73.15 | 16.67 | ~0.34 | ~0.02 |
| `study_10_bfi_free_psi.py` | 2 scales × 100 rep, 3 starts | 48.38 | 250 | ~3.36 | ~0.17 |
| `study_11_plugin_coverage.py` | 1 cond × 1 rep × 1 block, 3 starts | 32.06 | 10,000 | ~89.06 | ~4.45 |
| `study_12_param_recovery.py` | 1 shape × 1 rep, 3 starts | 4.88 | 25,333.33 | ~34.35 | ~1.72 |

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
