# Cross-Platform CI Check for `ordinvrisk`

This repository packages the release snapshots of `ordinvrisk-app` (Python) and `ordinvrisk-R` (R) together with a GitHub Actions workflow (`.github/workflows/cross-platform.yml`) to check numerical consistency and package tests across `windows-latest`, `macos-latest` (Apple silicon), and `ubuntu-latest`.

## How to Run and Download Artifacts

1. Push this repository to GitHub (default branch `main`) or trigger the workflow manually via **Actions -> Cross-Platform Check -> Run workflow** (`workflow_dispatch`).
2. After all matrix jobs finish (Python and R across Windows, macOS, and Ubuntu), open the workflow run page.
3. Scroll to the **Artifacts** section and download each platform-language archive:
   - `results-windows-latest-python`, `results-macos-latest-python`, `results-ubuntu-latest-python`
   - `results-windows-latest-r`, `results-macos-latest-r`, `results-ubuntu-latest-r`
   - `results-cross-language-summary` (per-platform Python vs. R formula comparison; outputs `not_compared` with exit code `0` if either artifact is absent)
   - `results-windows-latest-reproduction`, `results-macos-latest-reproduction`, `results-ubuntu-latest-reproduction` (from the `reproduction` job, which runs `reproduction/reproduce/reproduce_paper.py` and compares `reproduction/output/numbers.csv` against `reproduction/reference_windows_numbers.csv`, producing `compare_numbers_<os>.json`)
   - `results-windows-latest-simulation-smoke`, `results-macos-latest-simulation-smoke`, `results-ubuntu-latest-simulation-smoke` (from the `simulation-smoke` job, which runs reduced-scale smoke checks for studies 02, 03, 04, and 06 and compares them against `simulation/reference_windows_smoke/`, producing `compare_smoke_<os>.json` and `smoke_out/`)
4. Inside each artifact, inspect:
   - `summary_<os>_<lang>.json`: final label, step exit codes, and notes (e.g. `exact_equality_only` or R `WARNING`/`NOTE` entries).
   - `compare_<os>_python.json` or `compare_<os>_r_nolavaan.json` / `compare_<os>_r_lavaan.json`: per-case formula diffs and fitting-class diffs.
   - `status_<os>_<lang>.json`: raw exit codes for every step.

## Label Rules

Comparison quantities are split into two classes:

- **Formula class**: `D_s`, `D_u`, `K`, `original`, `corrected`, `D_tol`.
  - A quantity is `consistent` if `|diff| <= 1e-9`, or (`|ref| >= 1e-6` and `|diff| / |ref| <= 1e-9`); otherwise `inconsistent`.
  - Non-finite values, or `K`, `original`, `corrected` outside `[0, 1]`, are labeled `numerical_failure` and counted as `inconsistent`.
  - If either side is `not_applicable`, the quantity is `not_compared`. Missing keys in the reference file cause exit code `2`.
- **Fitting class**: Python `fit_m1` risk/parameters and `risk_interval_delta` intervals; R `params_from_lavaan` and `risk_from_lavaan`.
  - No pass/fail tolerance threshold is applied; maximum absolute and relative differences against the Windows reference are reported.
  - Status mismatch is flagged as `fit_status_differs` without affecting the formula-class label or script exit code.

Each language job receives the first matching label in priority order:

1. `not_run`: job incomplete, `SHA256SUMS.txt` mismatch, installation/version pin failure, or comparison exit code `2`.
2. `formula_inconsistent`: formula comparison exit code `1`.
3. `tests_failed`: `pytest` failed or `R CMD check` produced an `ERROR`. (`R CMD check` `WARNING`/`NOTE` messages are recorded verbatim and do not change the label; optional `lavaan` unavailability is marked `not_run` and does not change the label.)
4. `formula_consistent`: none of the above.

A platform's combined label is the higher-priority (earlier in the list) of its Python and R labels. Both documented risk tests (`test_documented_parameter_risk` and `test_documented_csv_risk`) use floating-point tolerance comparison (`abs <= 1e-12` or `rel <= 1e-10`); if `pytest` fails only on those two tests, the summary annotates `exact_equality_only` together with the maximum numerical difference.

## Notes and Caveats

- `macos-latest` on GitHub Actions runs on Apple silicon (ARM64).
- The `1e-9` tolerance is a diagnostic comparison criterion for formula quantities, not a guarantee of cross-platform reproducibility across arbitrary hardware, BLAS libraries, or future dependency versions.
- `not_run` is never interpreted as a pass. When multiple runs exist for the same commit, the first complete run is primary and subsequent runs are listed alongside it.
