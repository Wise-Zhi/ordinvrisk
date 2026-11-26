# ordinvrisk

Public repository accompanying the manuscript on observed-score Type I error risk from unequal unique variances in ordinal scales.

## Repository Structure

This repository combines three components corresponding to the manuscript:

1. **Software packages** (Section 6 of the manuscript):
   - `ordinvrisk-app/`: Python package (`ordinvrisk`) and local Shiny web application (`app.py`) for computing signed/unsigned score impact (`D_s`, `D_u`), calibrated risk (`K`), original and skewness-corrected Welch rejection probabilities, tolerable signed impact (`D_tol`), two-group M1 fitting (`fit_m1`), delta-method intervals, and Monte Carlo checks.
   - `ordinvrisk-R/`: R package (`ordinvrisk`) implementing the same analytic quantities, Monte Carlo checks, and `lavaan` integration (`params_from_lavaan`, `risk_from_lavaan`).
   - Root-level cross-platform check scripts (`check_reference.py`, `check_reference.R`, `compare_cross_lang.py`, `README_CI.md`) and `.github/workflows/cross-platform.yml`.
2. **Results and paper recomputation (`reproduction/`)** (Sections 3–6 and Appendix C):
   - Per-condition and per-replication raw result CSV tables (`reproduction/results/`), the public `bfi` dataset (`reproduction/data/`), and `reproduction/reproduce/reproduce_paper.py`, which recomputes all manuscript numerical results (`output/numbers.csv`) and regenerates the data and PDF figures (Figures 1, 3, 4, 5, and C1).
   - `reproduction/reference_windows_numbers.csv`: Windows 11 reference copy of `output/numbers.csv` used by the cross-platform workflow.
3. **Simulation and estimation code (`simulation/`)** (Sections 3–5):
   - Cleaned core Python package (`simulation/code/ordinvrisk_sim/`), twelve standalone study entry scripts (`simulation/code/studies/study_01_worst_case.py` through `study_12_param_recovery.py`), and default paper configurations and sealed condition grids (`simulation/code/configs/`).
   - `simulation/reference_windows_smoke/`: Windows 11 smoke-test reference JSON outputs for studies 02, 03, 04, and 06.

## Running Each Component

### 1. Software Packages (`ordinvrisk-app` and `ordinvrisk-R`)

#### PowerShell (Windows)

```powershell
# Install Python package and run release tests
python -m pip install -c constraints.txt ./ordinvrisk-app pytest
python -m pytest ordinvrisk-app/tests/test_release.py -v

# Launch the local Shiny web application
shiny run ordinvrisk-app/app.py

# Install and check the R package
R CMD INSTALL ordinvrisk-R
R CMD build ordinvrisk-R
R CMD check --no-manual ordinvrisk_0.1.0.tar.gz
```

#### bash (macOS / Linux)

```bash
# Install Python package and run release tests
python3 -m pip install -c constraints.txt ./ordinvrisk-app pytest
python3 -m pytest ordinvrisk-app/tests/test_release.py -v

# Launch the local Shiny web application
shiny run ordinvrisk-app/app.py

# Install and check the R package
R CMD INSTALL ordinvrisk-R
R CMD build ordinvrisk-R
R CMD check --no-manual ordinvrisk_0.1.0.tar.gz
```

See `ordinvrisk-app/README.md`, `ordinvrisk-R/README.md`, and `README_CI.md` for detailed usage and cross-platform CI instructions.

### 2. Recomputing Paper Numbers and Figures (`reproduction/`)

Dependencies: Python 3.12 with `numpy`, `scipy`, `pandas`, and `matplotlib` (pinned versions in `ci/constraints-py312.txt`).

#### PowerShell (Windows)

```powershell
Push-Location reproduction
python -B reproduce/reproduce_paper.py
Pop-Location
python -B ci/compare_numbers.py --reference reproduction/reference_windows_numbers.csv --actual reproduction/output/numbers.csv --out compare_numbers.json
```

#### bash (macOS / Linux)

```bash
(cd reproduction && python3 -B reproduce/reproduce_paper.py)
python3 -B ci/compare_numbers.py --reference reproduction/reference_windows_numbers.csv --actual reproduction/output/numbers.csv --out compare_numbers.json
```

### 3. Running Simulation Smoke Checks (`simulation/`)

#### PowerShell (Windows)

```powershell
Push-Location simulation
python -B code/studies/study_02_welch_approx.py --out smoke_out/s02 --max-conditions 2 --replications 100
python -B code/studies/study_03_calibration.py --out smoke_out/s03 --max-conditions 2 --replications 100
python -B code/studies/study_04_pooled_t.py --out smoke_out/s04 --max-conditions 2 --replications 100
python -B code/studies/study_06_robustness_local_dep.py --out smoke_out/s06 --max-conditions 2 --replications 100
Pop-Location
python -B ci/compare_smoke.py --reference-dir simulation/reference_windows_smoke --actual-dir simulation/smoke_out --out compare_smoke.json
```

#### bash (macOS / Linux)

```bash
(cd simulation && python3 -B code/studies/study_02_welch_approx.py --out smoke_out/s02 --max-conditions 2 --replications 100)
(cd simulation && python3 -B code/studies/study_03_calibration.py --out smoke_out/s03 --max-conditions 2 --replications 100)
(cd simulation && python3 -B code/studies/study_04_pooled_t.py --out smoke_out/s04 --max-conditions 2 --replications 100)
(cd simulation && python3 -B code/studies/study_06_robustness_local_dep.py --out smoke_out/s06 --max-conditions 2 --replications 100)
python3 -B ci/compare_smoke.py --reference-dir simulation/reference_windows_smoke --actual-dir simulation/smoke_out --out compare_smoke.json
```

See `simulation/README.md` for all twelve study scripts and full-scale execution instructions.

## Tested platforms

Windows 11 (local runs). macOS and Linux: pending the GitHub Actions run; this section will be updated from the workflow artifacts.

## License

- **Code (`.py` and `.R` files)**: Licensed under the MIT License (see `LICENSE.md`).
- **Results tables, documentation, and other non-code files**: Licensed under Creative Commons Attribution 4.0 International (CC BY 4.0; see `LICENSE.md`).
- **Third-party data (`reproduction/data/bfi.csv` and `reproduction/data/bfi_dictionary.csv`)**: Exported from the `bfi` dataset distributed with the R package `psychTools` (version 2.6.4, CRAN; Revelle, 2026) and retain their original license: GNU General Public License, version 2 or later (GPL >= 2).
