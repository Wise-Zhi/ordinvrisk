# ordinvrisk

Version **1.0.0**.

Public repository accompanying the manuscript on observed-score Type I error risk from unequal unique variances in ordinal scales.

## Repository Structure

This repository combines three components corresponding to the manuscript:

1. **Software packages** (Section 6 of the manuscript):
   - `ordinvrisk-app/`: Python package (`ordinvrisk`) and local Shiny web application (`app.py`) for computing signed/unsigned score impact (`D_s`, `D_u`), calibrated risk (`K`), original and skewness-corrected Welch rejection probabilities, tolerable signed impact (`D_tol`), a built-in demonstration fitter for raw data (`fit_m1`; five items, six options), delta-method intervals, and Monte Carlo checks.
   - `ordinvrisk-R/`: R package (`ordinvrisk`) implementing the same analytic quantities, Monte Carlo checks, and `lavaan` integration (`params_from_lavaan`, `risk_from_lavaan`).
   - Both packages provide pooled-variance risk (`pooled_risk`), focal latent variance (`psi`), `params_from_standardized`, and Welch `diagnostics`. The R package also provides `lavaan_syntax`.
   - Root-level cross-platform check scripts (`check_reference.py`, `check_reference.R`, `compare_cross_lang.py`, `README_CI.md`) and `.github/workflows/cross-platform.yml`.
2. **Results and paper recomputation (`reproduction/`)** (Sections 3–7, Appendix C, and Online Resource 1):
   - Per-condition and per-replication raw result CSV tables (`reproduction/results/`: `validation/`, `recovery/`, `bfi/`, `timing/`, `stress_test/`, `tse_helpful/`, `software_checks/`, `appendix_c/`), the public `bfi` dataset (`reproduction/data/`, from `psychTools` 2.6.4; archived WLSMV fits from `lavaan` 0.7-3 under R 4.6.2), `reproduction/reproduce/manuscript_map.csv`, and `reproduction/reproduce/reproduce_paper.py`, which recomputes 607 numerical summaries listed in `reproduction/output/numbers.csv`. The script exactly reproduces the data for five figures (Figures 1, 3, 4, 5, and C1) and writes simplified preview plots.
   - `reproduction/reference_windows_numbers.csv`: Windows 11 reference copy of `output/numbers.csv` (607 numerical summaries) used by the cross-platform workflow.
3. **Simulation and estimation code (`simulation/`)** (Sections 3–5):
   - Cleaned core Python package (`simulation/code/ordinvrisk_sim/`), nineteen standalone study entry scripts (`simulation/code/studies/study_01_worst_case.py` through `study_19_interval_comparison.py`), and default paper configurations and sealed condition grids (`simulation/code/configs/`).
   - `simulation/reference_windows_smoke/`: Windows 11 smoke-test reference JSON outputs for studies 02, 03, 04, and 06.

## Running Each Component

### 1. Software Packages (`ordinvrisk-app` and `ordinvrisk-R`)

When checking the R package with lavaan absent, set `_R_CHECK_FORCE_SUGGESTS_=false`.

#### PowerShell (Windows)

```powershell
# Install Python package (with Shiny web app) and run release tests
python -m pip install -c constraints.txt "./ordinvrisk-app[app]" pytest
python -m pytest ordinvrisk-app/tests -v

# Launch the local Shiny web application
python -B -m shiny run ordinvrisk-app/app.py

# Install and check the R package
R CMD INSTALL ordinvrisk-R
R CMD build ordinvrisk-R
R CMD check --no-manual ordinvrisk_1.0.0.tar.gz
```

#### bash (macOS / Linux)

```bash
# Install Python package (with Shiny web app) and run release tests
python3 -m pip install -c constraints.txt "./ordinvrisk-app[app]" pytest
python3 -m pytest ordinvrisk-app/tests -v

# Launch the local Shiny web application
python3 -B -m shiny run ordinvrisk-app/app.py

# Install and check the R package
R CMD INSTALL ordinvrisk-R
R CMD build ordinvrisk-R
R CMD check --no-manual ordinvrisk_1.0.0.tar.gz
```

See `ordinvrisk-app/README.md`, `ordinvrisk-R/README.md`, and `README_CI.md` for detailed usage and cross-platform CI instructions.

#### Installing Reproduction Dependencies

PowerShell (Windows):

```powershell
python -m pip install -c ci/constraints-py312.txt numpy==2.3.5 scipy==1.18.1 pandas==3.0.1 matplotlib==3.11.2
```

bash (macOS / Linux):

```bash
python3 -m pip install -c ci/constraints-py312.txt numpy==2.3.5 scipy==1.18.1 pandas==3.0.1 matplotlib==3.11.2
```

### 2. Recomputing Paper Numbers and Figures (`reproduction/`)

Run the commands from the repository root. The recomputation imports the Tse summaries from the sibling `ordinvrisk-app/` directory, so keep the repository layout intact.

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

See `simulation/README.md` for the original studies 01–12, the second-edition studies 13–19, and full-scale execution instructions.

## Tested platforms

On macOS and Linux, lavaan-derived quantities in the R simulation smoke outputs with Windows references of magnitude at least 1e-6 differed from those references by up to 0.000102190408 in relative terms and are compared with a relative tolerance of 0.001. Near-zero references use the original absolute tolerance of 1e-9. Windows-to-Windows reruns use the original tolerance.

For the previous edition of this repository, GitHub Actions tested `windows-latest`, `ubuntu-latest`, and `macos-latest` runners (Python 3.12, R 4.6.2) using `.github/workflows/cross-platform.yml`: Python package tests, `R CMD check` of the R package with and without `lavaan`, replay of the 236 numerical summaries in that edition's Windows reference (236 of 236 within 1e-9), a reduced-scale smoke run of the simulation code, and a Python–R cross-language comparison. Closed-form results agreed with the Windows reference to within 2e-13 (relative) on all three platforms; the built-in model fitter uses numerical optimization, so its estimates differed slightly across platforms (parameters by up to 3e-7, the resulting risk by up to 5e-9).

For the current edition's updated reproduction package (607 numerical summaries from the validation, empirical, timing, and stress-test results; `bfi` from `psychTools` 2.6.4, archived WLSMV results from `lavaan` 0.7-3 under R 4.6.2), exact replay was verified byte-for-byte across two clean runs on Windows, and GitHub Actions recomputed all 607 summaries on `windows-latest`, `ubuntu-latest`, and `macos-latest` runners (Python 3.12); all 607 agreed with `reproduction/reference_windows_numbers.csv` within the 1e-9 tolerance of `ci/compare_numbers.py`. The full-scale simulations and the web application interface were run on Windows 11 only.

The seven second-edition simulation entry points (studies 13–19) were run at reduced scale on all three runners; their outputs were compared with the Windows references, except for study 14, which is checked for completion only. The C and R interfaces to the compiled risk core were built and passed three fixed-point checks on all three runners. Together with studies 02, 03, 04 and 06, eleven of the nineteen simulation scripts are run on all three platforms; studies 01, 05 and 07–12 are run on Windows only.

## License

- **Code (`.py` and `.R` files)**: Licensed under the MIT License (see `LICENSE.md`).
- **Results tables, documentation, and other non-code files**: Licensed under Creative Commons Attribution 4.0 International (CC BY 4.0; see `LICENSE.md`).
- **Third-party data (`reproduction/data/bfi.csv` and `reproduction/data/bfi_dictionary.csv`)**: Exported from the `bfi` dataset distributed with the R package `psychTools` (version 2.6.4, CRAN; Revelle, 2026) and retain their original license: GNU General Public License, version 2 or later (GPL >= 2).
