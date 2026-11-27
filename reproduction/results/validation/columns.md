# Column Definitions: `validation/`

> Note: Column `d` is the unique-variance ratio r_θ (= θ_jf / θ_jr) in the manuscript, and column `theta` is θ_r.

## `equal_groups_conditions.csv`

- **Row unit**: One sealed validation condition from the equal-group grid (n_f = n_r >= 100; 100 conditions).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `ordinal` | `int` | Zero-based condition index in the equal-group grid (0..99). |
| `full_grid_id` | `int` | Condition index in the 46,080-condition full design space. |
| `C` | `int` | Number of response categories per item. |
| `J` | `int` | Number of items in the scale. |
| `p` | `int` | Number of items with unequal unique variances. |
| `d` | `float` | Focal-to-reference unique-variance ratio for noninvariant items. |
| `theta` | `float` | Reference-group unique variance. |
| `mode` | `str` | Loading pattern ('constant' or 'arithmetic'). |
| `shift` | `float` | Threshold shift in reference latent-response SD, √(λ_j² + θ_r), units. |
| `nr` | `int` | Reference-group sample size. |
| `ratio` | `float` | Group-size ratio n_f / n_r. |
| `alpha` | `float` | Focal-group latent mean (reference mean is 0). |
| `original_welch` | `float` | Original noncentral-t approximation to two-sided Welch rejection probability. |
| `corrected_welch` | `float` | Skewness-corrected approximation to two-sided Welch rejection probability. |
| `mc_welch_rejected` | `int` | Number of Monte Carlo replications rejecting the Welch t test at nominal level .05. |
| `mc_pooled_rejected` | `int` | Number of Monte Carlo replications rejecting the pooled-variance t test at nominal level .05. |
| `mc_R` | `int` | Total number of Monte Carlo replications. |

## `full_design_conditions.csv`

- **Row unit**: One sealed validation condition from the full-design grid (200 conditions).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `ordinal` | `int` | Zero-based condition index in the full-design grid (0..199). |
| `full_grid_id` | `int` | Condition index in the 46,080-condition full design space. |
| `C` | `int` | Number of response categories per item. |
| `J` | `int` | Number of items in the scale. |
| `p` | `int` | Number of items with unequal unique variances. |
| `d` | `float` | Focal-to-reference unique-variance ratio for noninvariant items. |
| `theta` | `float` | Reference-group unique variance. |
| `mode` | `str` | Loading pattern ('constant' or 'arithmetic'). |
| `shift` | `float` | Threshold shift in reference latent-response SD, √(λ_j² + θ_r), units. |
| `nr` | `int` | Reference-group sample size. |
| `ratio` | `float` | Group-size ratio n_f / n_r. |
| `alpha` | `float` | Focal-group latent mean (reference mean is 0). |
| `original_welch` | `float` | Original noncentral-t approximation to two-sided Welch rejection probability. |
| `corrected_welch` | `float` | Skewness-corrected approximation to two-sided Welch rejection probability. |
| `mc_welch_rejected` | `int` | Number of Monte Carlo replications rejecting the Welch t test at nominal level .05. |
| `mc_pooled_rejected` | `int` | Number of Monte Carlo replications rejecting the pooled-variance t test at nominal level .05. |
| `mc_R` | `int` | Total number of Monte Carlo replications. |

## `calibration_conditions.csv`

- **Row unit**: One sealed validation condition from the calibration grid (alpha = 0, .06 <= K <= .20; 200 conditions).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `ordinal` | `int` | Zero-based condition index in the calibration grid (0..199). |
| `full_grid_id` | `int` | Condition index in the 46,080-condition full design space. |
| `C` | `int` | Number of response categories per item. |
| `J` | `int` | Number of items in the scale. |
| `p` | `int` | Number of items with unequal unique variances. |
| `d` | `float` | Focal-to-reference unique-variance ratio for noninvariant items. |
| `theta` | `float` | Reference-group unique variance. |
| `mode` | `str` | Loading pattern ('constant' or 'arithmetic'). |
| `shift` | `float` | Threshold shift in reference latent-response SD, √(λ_j² + θ_r), units. |
| `nr` | `int` | Reference-group sample size. |
| `ratio` | `float` | Group-size ratio n_f / n_r. |
| `alpha` | `float` | Focal-group latent mean (0 for all calibration conditions). |
| `D_s` | `float` | Signed scale-level dMACS effect size. |
| `D_u` | `float` | Unsigned scale-level dMACS effect size. |
| `K` | `float` | Screening calibration formula value. |
| `original_welch` | `float` | Original noncentral-t approximation to two-sided Welch rejection probability. |
| `corrected_welch` | `float` | Skewness-corrected approximation to two-sided Welch rejection probability. |
| `mc_welch_rejected` | `int` | Number of Monte Carlo replications rejecting the Welch t test at nominal level .05. |
| `mc_pooled_rejected` | `int` | Number of Monte Carlo replications rejecting the pooled-variance t test at nominal level .05. |
| `mc_R` | `int` | Total number of Monte Carlo replications. |

## `design_space_meta.csv`

- **Row unit**: One summary row recording the full design-space size and eligible pool sizes for the calibration and pooled-variance grids.
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `full_design_size` | `int` | Total number of conditions in the full factorial design space. |
| `calibration_pool_size` | `int` | Number of eligible conditions for the calibration grid (alpha = 0, .06 <= K <= .20). |
| `pooled_remaining_size` | `int` | Number of conditions remaining in the full design after excluding all earlier grids and development sets. |

## `pooled_conditions.csv`

- **Row unit**: One sealed validation condition from the pooled-variance t-test grid (200 conditions).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `ordinal` | `int` | Zero-based condition index in the pooled-variance grid (0..199). |
| `full_grid_id` | `int` | Condition index in the 46,080-condition full design space. |
| `C` | `int` | Number of response categories per item. |
| `J` | `int` | Number of items in the scale. |
| `p` | `int` | Number of items with unequal unique variances. |
| `d` | `float` | Focal-to-reference unique-variance ratio for noninvariant items. |
| `theta` | `float` | Reference-group unique variance. |
| `mode` | `str` | Loading pattern ('constant' or 'arithmetic'). |
| `shift` | `float` | Threshold shift in reference latent-response SD, √(λ_j² + θ_r), units. |
| `nr` | `int` | Reference-group sample size. |
| `ratio` | `float` | Group-size ratio n_f / n_r. |
| `alpha` | `float` | Focal-group latent mean (reference mean is 0). |
| `original_pooled` | `float` | Original equal-variance noncentral-t approximation for pooled-variance t test. |
| `normal_satt_pooled` | `float` | Rescaled normal-theory Satterthwaite approximation without Edgeworth terms. |
| `selected_pooled` | `float` | Selected pooled-variance approximation (normal part plus Q_1 and Q_2 Edgeworth terms). |
| `mc_welch_rejected` | `int` | Number of Monte Carlo replications rejecting the Welch t test at nominal level .05. |
| `mc_pooled_rejected` | `int` | Number of Monte Carlo replications rejecting the pooled-variance t test at nominal level .05. |
| `mc_R` | `int` | Total number of Monte Carlo replications. |

## `development_conditions.csv`

- **Row unit**: One condition from the 200-condition development set used to develop the skewness-corrected approximation.
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `ordinal` | `int` | Zero-based condition index in the development set (0..199). |
| `C` | `int` | Number of response categories per item. |
| `J` | `int` | Number of items in the scale. |
| `p` | `int` | Number of items with unequal unique variances. |
| `d` | `float` | Focal-to-reference unique-variance ratio for noninvariant items. |
| `theta` | `float` | Reference-group unique variance. |
| `mode` | `str` | Loading pattern ('constant' or 'arithmetic'). |
| `shift` | `float` | Threshold shift in reference latent-response SD, √(λ_j² + θ_r), units. |
| `nr` | `int` | Reference-group sample size. |
| `ratio` | `float` | Group-size ratio n_f / n_r. |
| `alpha` | `float` | Focal-group latent mean (reference mean is 0). |
| `original_welch` | `float` | Original noncentral-t approximation to two-sided Welch rejection probability. |
| `corrected_welch` | `float` | Skewness-corrected approximation to two-sided Welch rejection probability. |
| `mc_welch_rejected` | `int` | Number of Monte Carlo replications rejecting the Welch t test at nominal level .05. |
| `mc_pooled_rejected` | `int` | Number of Monte Carlo replications rejecting the pooled-variance t test at nominal level .05. |
| `mc_R` | `int` | Total number of Monte Carlo replications. |

## `error_distribution_calibration.csv`

- **Row unit**: One condition from the 200-condition calibration grid with analytic approximations and both Welch and pooled-variance MC counts (for error-distribution and K-vs-pooled analyses).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `ordinal` | `int` | Zero-based condition index in the calibration grid (0..199). |
| `full_grid_id` | `int` | Condition index in the 46,080-condition full design space. |
| `C` | `int` | Number of response categories per item. |
| `J` | `int` | Number of items in the scale. |
| `p` | `int` | Number of items with unequal unique variances. |
| `d` | `float` | Focal-to-reference unique-variance ratio for noninvariant items. |
| `theta` | `float` | Reference-group unique variance. |
| `mode` | `str` | Loading pattern ('constant' or 'arithmetic'). |
| `shift` | `float` | Threshold shift in reference latent-response SD, √(λ_j² + θ_r), units. |
| `nr` | `int` | Reference-group sample size. |
| `ratio` | `float` | Group-size ratio n_f / n_r. |
| `alpha` | `float` | Focal-group latent mean (0 for all calibration conditions). |
| `K` | `float` | Screening calibration formula value. |
| `original_welch` | `float` | Original noncentral-t approximation to two-sided Welch rejection probability. |
| `corrected_welch` | `float` | Skewness-corrected approximation to two-sided Welch rejection probability. |
| `mc_welch_rejected` | `int` | Number of Monte Carlo replications rejecting the Welch t test at nominal level .05. |
| `mc_pooled_rejected` | `int` | Number of Monte Carlo replications rejecting the pooled-variance t test at nominal level .05. |
| `mc_R` | `int` | Total number of Monte Carlo replications. |

## `robustness_link_latent.csv`

- **Row unit**: One condition from the link and latent-distribution robustness study (100 logit [L], 100 skew-normal latent [S], 100 both [LS]; 300 conditions).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `condition_id` | `str` | Condition identifier (L_000..L_099, S_000..S_099, LS_000..LS_099). |
| `model` | `str` | Data-generating model ('L' = logit link, 'S' = skew-normal latent, 'LS' = both). |
| `ordinal` | `int` | Zero-based condition index within model (0..99). |
| `full_grid_id` | `int` | Condition index in the 46,080-condition full design space. |
| `C` | `int` | Number of response categories per item. |
| `J` | `int` | Number of items in the scale. |
| `p` | `int` | Number of items with unequal unique variances. |
| `d` | `float` | Focal-to-reference unique-variance ratio for noninvariant items. |
| `theta` | `float` | Reference-group unique variance. |
| `mode` | `str` | Loading pattern ('constant' or 'arithmetic'). |
| `shift` | `float` | Threshold shift in reference latent-response SD, √(λ_j² + θ_r), units. |
| `nr` | `int` | Reference-group sample size. |
| `ratio` | `float` | Group-size ratio n_f / n_r. |
| `alpha` | `float` | Focal-group latent mean (reference mean is 0). |
| `true_model_original` | `float` | Original approximation using cumulants from the true generating model. |
| `true_model_corrected` | `float` | Skewness-corrected approximation using cumulants from the true generating model. |
| `misspecified_original` | `float` | Original approximation using cumulants from a misspecified probit-normal model. |
| `misspecified_corrected` | `float` | Skewness-corrected approximation using cumulants from a misspecified probit-normal model. |
| `mc_welch_rejected` | `int` | Number of Monte Carlo replications rejecting the Welch t test at nominal level .05. |
| `mc_pooled_rejected` | `int` | Number of Monte Carlo replications rejecting the pooled-variance t test at nominal level .05. |
| `mc_R` | `int` | Total number of Monte Carlo replications. |

## `robustness_local_dependence.csv`

- **Row unit**: One (condition, residual-correlation rho) cell from the local-dependence robustness study (100 conditions x 4 rho levels in {0, .1, .2, .3} = 400 rows).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `ordinal` | `int` | Zero-based condition index (0..99). |
| `full_grid_id` | `int` | Condition index in the 46,080-condition full design space. |
| `rho` | `float` | Residual correlation between items 1 and 2 (0.0, 0.1, 0.2, or 0.3). |
| `C` | `int` | Number of response categories per item. |
| `J` | `int` | Number of items in the scale. |
| `p` | `int` | Number of items with unequal unique variances. |
| `d` | `float` | Focal-to-reference unique-variance ratio for noninvariant items. |
| `theta` | `float` | Reference-group unique variance. |
| `mode` | `str` | Loading pattern ('constant' or 'arithmetic'). |
| `shift` | `float` | Threshold shift in reference latent-response SD, √(λ_j² + θ_r), units. |
| `nr` | `int` | Reference-group sample size. |
| `ratio` | `float` | Group-size ratio n_f / n_r. |
| `alpha` | `float` | Focal-group latent mean (0 for all local-dependence conditions). |
| `true_model_original` | `float` | Original approximation using cumulants that model the item-pair dependence. |
| `true_model_corrected` | `float` | Skewness-corrected approximation using cumulants that model the item-pair dependence. |
| `ignore_dep_original` | `float` | Original approximation ignoring local dependence. |
| `ignore_dep_corrected` | `float` | Skewness-corrected approximation ignoring local dependence. |
| `variance_r_true` | `float` | Exact sum-score variance in the reference group under the true model at this rho. |
| `variance_f_true` | `float` | Exact sum-score variance in the focal group under the true model at this rho. |
| `mc_welch_rejected` | `int` | Number of Monte Carlo replications rejecting the Welch t test at nominal level .05. |
| `mc_pooled_rejected` | `int` | Number of Monte Carlo replications rejecting the pooled-variance t test at nominal level .05. |
| `mc_R` | `int` | Total number of Monte Carlo replications. |
