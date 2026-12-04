# Tse example files

`params_base.json` contains the seven-item BACS example on the theta scale. `lambda` and `tau` are shared loadings and thresholds. `theta_r` and `theta_f` are group-specific residual variances. `alpha` is the focal latent mean under the null.

`results.csv` contains the 70 residual-noninvariance conditions and five invariance controls. Each row has these columns.

| Column | Meaning |
|---|---|
| `condition_type` | `noninvariant` for a changed focal residual variance or `invariant` for a control |
| `item` | One-based index of the changed item, or 0 for a control |
| `theta_f` | Focal residual variance assigned to that item, or 1 for a control |
| `n_r`, `n_f` | Reference and focal sample sizes |
| `D_s`, `D_u` | Standardized mean difference and the unsigned discrepancy |
| `K` | Calibration formula rejection probability |
| `original`, `corrected` | Original and corrected Welch rejection probabilities |
| `D_tol` | Tolerable absolute standardized mean difference for a rejection probability of 0.10 |

`mc.csv` shares the first five design columns and the `original` and `corrected` columns with `results.csv`. Its additional columns describe the Monte Carlo check.

| Column | Meaning |
|---|---|
| `R` | Number of Monte Carlo replications |
| `seed` | Integer seed or child of the indicated NumPy `SeedSequence`, indexed from 0 |
| `rejected`, `mc_rate` | Rejection count and fraction |
| `ci_low`, `ci_high`, `confidence` | Wilson interval endpoints and nominal coverage |
| `diff_corrected_mc` | Corrected probability minus Monte Carlo rejection fraction |
| `in_ci` | Whether the corrected probability falls in the closed Wilson interval |
| `wall_seconds` | Elapsed time in seconds |
