# Column Definitions: `timing/`

## `benchmark_designs.csv`

- **Row unit**: One timed design from the 36-design benchmark (J in {5, 10, 20, 40}, C in {2, 5, 7}, n_r = n_f in {100, 1000, 3000}; 36 rows).
- **Missing values**: Represented as empty string (`mc_100000_rejected` and `mc_100000_R` are empty for the 4 designs whose R = 100,000 timing was extrapolated: designs 27, 30, 33, and 36).

| Column | Type | Description |
|---|---|---|
| `design_id` | `int` | Design identifier (1..36). |
| `run_batch` | `str` | Timing batch ('batch_1' for designs 1..32, 'batch_1_measured_batch_2_extrapolated' for 33, 'batch_2' for 34..36). |
| `J` | `int` | Number of items. |
| `C` | `int` | Number of response categories per item. |
| `n` | `int` | Sample size per group (n_r = n_f = n). |
| `delta` | `float` | Exact population mean sum-score difference. |
| `D_s` | `float` | Signed scale-level dMACS. |
| `K` | `float` | Calibration formula K. |
| `original_welch` | `float` | Original Welch risk approximation. |
| `corrected_welch` | `float` | Skewness-corrected Welch risk approximation. |
| `evaluate_wall_median_s` | `float` | Median wall-clock time in seconds for `evaluate()` (10 measurements). |
| `evaluate_wall_iqr_s` | `float` | Interquartile range of wall-clock time in seconds for `evaluate()`. |
| `evaluate_cpu_median_s` | `float` | Median CPU time in seconds for `evaluate()`. |
| `calibration_K_wall_median_s` | `float` | Median wall-clock time in seconds for `calibration_K()`. |
| `evaluate_plus_K_wall_median_s` | `float` | Median wall-clock time in seconds for `evaluate()` followed by `calibration_K()`. |
| `mc_1000_wall_median_s` | `float` | Median wall-clock time in seconds for `mc_check(..., R=1000)` (10 measurements). |
| `mc_1000_cpu_median_s` | `float` | Median CPU time in seconds for `mc_check(..., R=1000)`. |
| `mc_1000_rejected` | `int` | Monte Carlo Welch rejections at R = 1,000. |
| `mc_1000_R` | `int` | Replications (1,000). |
| `mc_10000_wall_median_s` | `float` | Median wall-clock time in seconds for `mc_check(..., R=10000)` (3 measurements). |
| `mc_10000_wall_min_s` | `float` | Minimum wall-clock time in seconds across 3 measurements at R = 10,000. |
| `mc_10000_wall_max_s` | `float` | Maximum wall-clock time in seconds across 3 measurements at R = 10,000. |
| `mc_10000_cpu_median_s` | `float` | Median CPU time in seconds at R = 10,000. |
| `mc_10000_rejected` | `int` | Monte Carlo Welch rejections at R = 10,000. |
| `mc_10000_R` | `int` | Replications (10,000). |
| `mc_100000_status` | `str` | Whether R = 100,000 was 'measured' (32 designs) or 'extrapolated' (4 designs). |
| `mc_100000_wall_s` | `float` | Measured (1 run) or extrapolated (10x R = 10,000 median) wall-clock time in seconds. |
| `mc_100000_cpu_s` | `float` | Measured or extrapolated CPU time in seconds at R = 100,000. |
| `mc_100000_rejected` | `int` | Monte Carlo Welch rejections at R = 100,000 (empty if extrapolated). |
| `mc_100000_R` | `int` | Replications (100,000; empty if extrapolated). |

## `repeat_check.csv`

- **Row unit**: One timing run of design 32 (J = 40, C = 5, n = 1,000) used to check cross-batch timing stability (3 rows).
- **Missing values**: Represented as empty string (none present).

| Column | Type | Description |
|---|---|---|
| `run_label` | `str` | Run identifier ('batch_1_initial', 'batch_2_before', or 'batch_2_after'). |
| `design_id` | `int` | Design identifier (32). |
| `J` | `int` | Number of items (40). |
| `C` | `int` | Number of categories (5). |
| `n` | `int` | Sample size per group (1,000). |
| `evaluate_wall_median_s` | `float` | Median wall-clock time in seconds for `evaluate()`. |
| `calibration_K_wall_median_s` | `float` | Median wall-clock time in seconds for `calibration_K()`. |
| `evaluate_plus_K_wall_median_s` | `float` | Median wall-clock time in seconds for `evaluate()` + `calibration_K()`. |
| `mc_1000_wall_median_s` | `float` | Median wall-clock time in seconds for R = 1,000. |
| `mc_10000_wall_median_s` | `float` | Median wall-clock time in seconds for R = 10,000. |
| `mc_100000_wall_s` | `float` | Wall-clock time in seconds for R = 100,000. |
| `mc_100000_cpu_s` | `float` | CPU time in seconds for R = 100,000. |
| `mc_1000_rejected` | `int` | Monte Carlo Welch rejections at R = 1,000. |
| `mc_10000_rejected` | `int` | Monte Carlo Welch rejections at R = 10,000. |
| `mc_100000_rejected` | `int` | Monte Carlo Welch rejections at R = 100,000. |
