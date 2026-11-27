# Reproduction Package: Results and Paper Number Recomputation

This package contains the per-condition and per-replication result tables (CSV), the public `bfi` dataset, and a self-contained Python script that recomputes every numerical result and reproduces the data and PDF figures (Figures 1, 3, 4, 5, and C1) reported in the manuscript.

## Directory Structure

- `data/`
  - `bfi.csv`: Item responses from the `bfi` dataset (2,800 respondents, 25 six-category items) distributed with the R package `psychTools` version 2.6.4 (Revelle, 2026), obtained from CRAN.
  - `bfi_dictionary.csv`: Item keying and scale dictionary for `bfi.csv`.
- `results/`
  - `validation/`: Per-condition raw Monte Carlo counts and analytic approximations for the equal-group (100 conditions), full-design (200 conditions), calibration (200 conditions), pooled-variance *t* (200 conditions), development (200 conditions), error-distribution/calibration-grid comparison (200 conditions), link/latent-distribution robustness (300 conditions), and local-dependence robustness (100 conditions x 4 correlation levels) studies, plus design-space metadata and `columns.md`.
  - `recovery/`: Parameter-recovery study summary across 76 configurations (`shape_summary.csv`) and per-replication summary across 7,600 replications (`replications.csv`), plus `columns.md`.
  - `bfi/`: Empirical illustration tables for the five `bfi` scales (`scale_estimates.csv`), 500 parametric bootstrap resamples per scale (`bootstrap_replications.csv`), focal latent-variance sensitivity (`latent_variance_sensitivity.csv`), plug-in risk accuracy across 6 conditions x 500 datasets (`plugin_accuracy_conditions.csv`, `plugin_accuracy_datasets.csv`), and latent mean comparisons (`latent_mean_comparison.csv`), plus `columns.md`.
  - `software_checks/`: Reference outputs from the software tutorial examples and cross-language R/Python regression checks, plus `columns.md`.
  - `appendix_c/`: Parameter specification for the closed-form binary-item worst-threshold curves (Figure C1), plus `columns.md`.
- `reproduce/`
  - `reproduce_paper.py`: Reads only `results/` and `data/` using relative paths and writes recomputed manuscript numbers (`output/numbers.csv`) and figure data/PDFs (`output/figures/Figure_1.*`, `Figure_3.*`, `Figure_4.*`, `Figure_5.*`, `Figure_C1.*`).
- `LICENSE.md`: Licensing terms (MIT for code, CC BY 4.0 for data/results/documentation, with upstream license noted for `bfi`).

## Dependencies

Tested with:
- Python 3.12.14
- `numpy` 2.3.5
- `scipy` 1.18.1
- `pandas` 3.0.1
- `matplotlib` 3.11.2

Platform note: The exact replay was run on Windows, macOS and Linux (GitHub Actions runners, Python 3.12) and reproduced all 236 reported numbers within 1e-9 on each platform. The script uses only cross-platform Python standard library calls and the packages listed above, with relative paths.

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
- `output/numbers.csv`: Full-precision recomputed values for all manuscript results, indexed by identifier and manuscript location.
- `output/figures/Figure_1_data.csv` and `Figure_1.pdf`
- `output/figures/Figure_3_data.csv` and `Figure_3.pdf` (tolerable signed scale-level effect `D_tol` curves)
- `output/figures/Figure_4_data.csv` and `Figure_4.pdf` (approximate versus Monte Carlo rejection probability scatter plots)
- `output/figures/Figure_5_data.csv` and `Figure_5.pdf`
- `output/figures/Figure_C1_data.csv` and `Figure_C1.pdf`

## Data Source and Citation

The `bfi` dataset (`data/bfi.csv` and `data/bfi_dictionary.csv`) is distributed with the R package `psychTools` (version 2.6.4) on CRAN under GPL (>= 2):

- Revelle, W. (2026). *psychTools: Tools to Accompany the 'psych' Package for Psychological Research* (R package version 2.6.4). CRAN. https://CRAN.R-project.org/package=psychTools
- Original item source: International Personality Item Pool (IPIP; Goldberg, 1999), collected as part of the SAPA project (Revelle, Wilt, & Rosenthal, 2010).
