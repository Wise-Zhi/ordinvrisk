# Reproduction Package: Results and Paper Number Recomputation

This package contains the per-condition and per-replication result tables (CSV), the public `bfi` dataset, and a Python script that recomputes the reported numerical summaries listed in `reproduction/output/numbers.csv`. The script exactly reproduces the data for five figures (Figures 1, 3, 4, 5, and C1) and writes simplified preview plots.

## Directory Structure

- `data/`
  - `bfi.csv`: Item responses from the `bfi` dataset (2,800 respondents, 25 six-category items) distributed with the R package `psychTools` version 2.6.4 (Revelle, 2026), obtained from CRAN.
  - `bfi_dictionary.csv`: Item keying and scale dictionary for `bfi.csv`.
- `results/`
  - `validation/`: Per-condition raw Monte Carlo counts and analytic approximations for the equal-group (100 conditions), full-design (200 conditions), calibration (200 conditions), pooled-variance *t* (200 conditions), development (200 conditions), error-distribution/calibration-grid comparison (200 conditions), K error decomposition (`calibration_error_decomposition.csv`, 200 conditions), group-specific loadings and thresholds (`partial_invariance_conditions.csv`, 516 conditions), link/latent-distribution robustness (300 conditions), and local-dependence robustness (100 conditions x 4 correlation levels) studies, plus design-space metadata and `columns.md`. The two pooled candidate tables (`pooled_selection_candidates.csv` and `pooled_sealed_candidates.csv`) each give 200 conditions with analytic candidate rates and the pooled Monte Carlo rejection counts.
  - `recovery/`: Parameter-recovery study summary across 76 configurations (`shape_summary.csv`) and per-replication summary across 7,600 replications (`replications.csv`), plus `columns.md`.
  - `bfi/`: Empirical illustration tables for the five `bfi` scales (`scale_estimates.csv`), 500 parametric bootstrap resamples per scale (`bootstrap_replications.csv`), focal latent-variance sensitivity (`latent_variance_sensitivity.csv`), ML plug-in risk accuracy across 6 conditions x 500 datasets (`plugin_accuracy_conditions.csv`, `plugin_accuracy_datasets.csv`), latent mean comparisons (`latent_mean_comparison.csv`), multi-group WLSMV invariance tests (`wlsmv_invariance_models.csv`, `wlsmv_invariance_lrt.csv`; `lavaan` 0.7-3, R 4.6.2), Agreeableness alternative WLSMV measurement models (`agreeableness_models.csv`, `agreeableness_model_fits.csv`), WLSMV plug-in risk accuracy across 8 conditions x 500 datasets (`wlsmv_plugin_conditions.csv`, `wlsmv_plugin_datasets.csv`), and first-order delta, second-order delta, and parameter-sampling interval comparisons across 14 conditions x 500 datasets (`interval_comparison_conditions.csv`, `interval_comparison_replications.csv`), plus `columns.md`.
  - `timing/`: Computing-time benchmark across 36 designs (`benchmark_designs.csv`) and design-32 cross-batch repeat check (`repeat_check.csv`), plus `columns.md`.
  - `stress_test/`: Stress-test results for 228 deliberately difficult conditions (`difficult_conditions.csv`) and 160 independently sampled conditions evaluating the failure diagnostic (`independent_conditions.csv`), plus `columns.md`.
  - `tse_helpful/`: Published-parameter appraisal example (`results.csv`, `mc.csv`, `params_base.json`), plus `columns.md`.
  - `software_checks/`: Reference outputs from the software tutorial examples and cross-language R/Python regression checks, plus `columns.md`.
  - `appendix_c/`: Parameter specification for the closed-form binary-item worst-threshold curves (Figure C1), plus `columns.md`.
- `reproduce/`
  - `reproduce_paper.py`: Reads `results/` and `data/` using relative paths and imports from the sibling `ordinvrisk-app/` directory for the Tse summaries and writes recomputed manuscript numbers (`output/numbers.csv`, 607 quantities) and figure data/PDFs (`output/figures/Figure_1.*`, `Figure_3.*`, `Figure_4.*`, `Figure_5.*`, `Figure_C1.*`).
  - `manuscript_map.csv`: Mapping from quantity identifiers to manuscript/supplement locations, text formatting, and decimal rounding rules merged into `output/numbers.csv`.
- `LICENSE.md`: Licensing terms (MIT for code, CC BY 4.0 for data/results/documentation, with upstream license noted for `bfi`).

## Dependencies

Tested with:
- Python 3.12.14
- `numpy` 2.3.5
- `scipy` 1.18.1
- `pandas` 3.0.1
- `matplotlib` 3.11.2

Platform note: For this updated edition (607 numerical summaries), exact replay has been run on Windows only (verified byte-for-byte across two clean runs and checked against `reference_windows_numbers.csv` with `ci/compare_numbers.py`). Exact replay on macOS and Linux will be executed by the repository's GitHub Actions workflow after push and has not yet been run for this edition. The earlier three-platform replay (Windows, macOS, and Linux via GitHub Actions, 236 of 236 numbers within 1e-9) applies to the previous edition. Archived WLSMV results in `results/bfi/` were produced with `lavaan` 0.7-3 under R 4.6.2, and `data/bfi.csv` comes from `psychTools` 2.6.4. Keep the repository layout intact, including `ordinvrisk-app/`, when running the recomputation. The script uses the standard library and the packages listed above.

## How to Run

Run from the root directory of this package (the directory containing this `README.md`). Expected runtime is under 1 minute on a modern desktop CPU.

### PowerShell (Windows)

```powershell
python reproduce/reproduce_paper.py
```

### Bash (Linux / macOS)

```bash
python3 reproduce/reproduce_paper.py
```

### Outputs

Running the script creates `output/` inside the package directory:
- `output/numbers.csv`: Full-precision recomputed numerical summaries, indexed by identifier and manuscript location.
- `output/figures/Figure_1_data.csv` and `Figure_1.pdf`
- `output/figures/Figure_3_data.csv` and `Figure_3.pdf` (tolerable signed scale-level effect `D_tol` curves)
- `output/figures/Figure_4_data.csv` and `Figure_4.pdf` (approximate versus Monte Carlo rejection probability scatter plots)
- `output/figures/Figure_5_data.csv` and `Figure_5.pdf`
- `output/figures/Figure_C1_data.csv` and `Figure_C1.pdf`

## Data Source and Citation

The `bfi` dataset (`data/bfi.csv` and `data/bfi_dictionary.csv`) is distributed with the R package `psychTools` (version 2.6.4) on CRAN under GPL (>= 2):

- Revelle, W. (2026). *psychTools: Tools to Accompany the 'psych' Package for Psychological Research* (R package version 2.6.4). CRAN. https://CRAN.R-project.org/package=psychTools
- Original item source: International Personality Item Pool (IPIP; Goldberg, 1999), collected as part of the SAPA project (Revelle, Wilt, & Rosenthal, 2010).
