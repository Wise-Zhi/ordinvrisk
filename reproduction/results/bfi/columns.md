# Column Definitions: `bfi/`

## `scale_estimates.csv`

- **Row unit**: One bfi personality scale (Agreeableness, Conscientiousness, Extraversion, Neuroticism, Openness; 5 rows).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `scale` | `str` | Single-letter bfi scale code (A, C, E, N, O). |
| `nr` | `int` | Reference-group (men) sample size after listwise deletion. |
| `nf` | `int` | Focal-group (women) sample size after listwise deletion. |
| `D_s` | `float` | Signed scale-level dMACS. |
| `D_u` | `float` | Unsigned scale-level dMACS. |
| `K` | `float` | Calibration formula K. |
| `original` | `float` | Original noncentral-t risk approximation. |
| `corrected` | `float` | Skewness-corrected risk approximation. |
| `D_tol` | `float` | Tolerable signed effect size at e = .10. |
| `delta_se` | `float` | Delta-method standard error of corrected risk. |
| `delta_se_logit` | `float` | Delta-method standard error on the logit scale. |
| `delta_ci_lo` | `float` | Lower endpoint of 95% delta-method CI for corrected risk. |
| `delta_ci_hi` | `float` | Upper endpoint of 95% delta-method CI for corrected risk. |
| `mc_rejected` | `int` | Monte Carlo Welch rejections under fitted model with alpha = 0. |
| `mc_R` | `int` | Total Monte Carlo replications. |
| `observed_welch_t` | `float` | Observed Welch t statistic on raw bfi sum scores. |
| `observed_welch_df` | `float` | Observed Welch degrees of freedom. |
| `observed_welch_p` | `float` | Observed two-sided Welch p value. |

## `bootstrap_replications.csv`

- **Row unit**: One parametric bootstrap resample for a bfi scale (5 scales x 500 resamples = 2,500 rows).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `scale` | `str` | Single-letter bfi scale code (A, C, E, N, O). |
| `resample_index` | `int` | Zero-based bootstrap resample index (0..499). |
| `fit_usable` | `bool` | Whether the refitted model met convergence and curvature rules. |
| `corrected` | `float` | Bootstrap corrected risk estimate (empty if fit unusable). |
| `original` | `float` | Bootstrap original risk estimate (empty if fit unusable). |
| `K` | `float` | Bootstrap calibration K (empty if fit unusable). |
| `D_s` | `float` | Bootstrap signed scale-level dMACS (empty if fit unusable). |
| `D_u` | `float` | Bootstrap unsigned scale-level dMACS (empty if fit unusable). |

## `latent_variance_sensitivity.csv`

- **Row unit**: One bfi scale under the sensitivity model with freed focal latent variance psi_f (5 rows).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `scale` | `str` | Single-letter bfi scale code (A, C, E, N, O). |
| `nr` | `int` | Reference-group sample size. |
| `nf` | `int` | Focal-group sample size. |
| `psi_f` | `float` | Estimated focal-group latent variance (reference fixed at 1). |
| `D_s` | `float` | Signed scale-level dMACS under freed psi_f. |
| `original` | `float` | Original risk approximation under freed psi_f. |
| `corrected` | `float` | Skewness-corrected risk approximation under freed psi_f. |
| `mc_welch_rejected` | `int` | Monte Carlo Welch rejections under refitted model with alpha = 0. |
| `mc_pooled_rejected` | `int` | Monte Carlo pooled-variance t rejections under refitted model with alpha = 0. |
| `mc_R` | `int` | Total Monte Carlo replications. |

## `plugin_accuracy_conditions.csv`

- **Row unit**: One condition from the plug-in risk accuracy study (6 conditions derived from bfi Agreeableness, Conscientiousness, and null Agreeableness at observed sizes and 300/group).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `condition` | `int` | Condition identifier (0..5). |
| `truth_approximation` | `float` | True-parameter corrected risk approximation. |
| `truth_mc_rejections` | `int` | Monte Carlo Welch rejections under true generating parameters. |
| `truth_mc_trials` | `int` | Total Monte Carlo trials under true generating parameters (1,000,000). |

## `plugin_accuracy_datasets.csv`

- **Row unit**: One simulated dataset from the plug-in risk accuracy study (6 conditions x 500 datasets = 3,000 rows).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `condition` | `int` | Condition identifier (0..5). |
| `dataset_index` | `int` | Zero-based dataset index within condition (0..499). |
| `fit_usable` | `bool` | Whether the refitted model met convergence and curvature rules. |
| `point` | `float` | Plug-in corrected risk estimate (empty if unavailable). |
| `interval_a_available` | `bool` | Whether the 95% delta-method interval was available. |
| `interval_a_lo` | `float` | Lower endpoint of 95% delta-method CI (empty if unavailable). |
| `interval_a_hi` | `float` | Upper endpoint of 95% delta-method CI (empty if unavailable). |

## `latent_mean_comparison.csv`

- **Row unit**: One (bfi scale, invariance model) fit for latent-mean comparison (5 scales x 2 models [M1 = free unique variances, M0 = equal unique variances] = 10 rows).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `scale` | `str` | Single-letter bfi scale code (A, C, E, N, O). |
| `model` | `str` | Model specification ('M1' = free focal unique variances, 'M0' = equal unique variances). |
| `free_ll` | `float` | Log-likelihood with focal latent mean alpha free. |
| `zero_ll` | `float` | Log-likelihood with focal latent mean alpha constrained to 0. |
| `free_usable` | `bool` | Whether the free-alpha fit met usability rules. |
| `zero_usable` | `bool` | Whether the zero-alpha fit met usability rules. |
| `alpha` | `float` | Estimated latent mean difference (women minus men, in reference latent SD units). |
| `se` | `float` | Standard error of alpha. |
| `wald_z` | `float` | Wald z statistic for alpha = 0. |
| `wald_p` | `float` | Two-sided Wald p value. |
| `lr_stat` | `float` | Likelihood-ratio test statistic for alpha = 0. |
| `lr_p` | `float` | Likelihood-ratio test p value (1 df). |
| `df` | `int` | Degrees of freedom for the likelihood-ratio test. |
