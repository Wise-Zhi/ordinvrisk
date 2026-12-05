# Column Definitions: `bfi/`

## `interval_comparison_likelihood_checkpoints.json.gz`

Each JSON key has the form `source_condition:replication`. Source conditions 0 through 5 correspond to interval-comparison conditions 8 through 13. Each has 500 replications numbered from 0. `root` is the integer seed and `spawn_key` is the ordered pair of source condition and replication used to regenerate the dataset. `fit_starts` holds the ten optimizer results in start order, including parameter vectors, log likelihoods, convergence flags and quadrature histories.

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
## `wlsmv_invariance_models.csv`

- **Row unit**: One (bfi scale, multiple-group WLSMV invariance model) fit (5 scales x 6 models M0..M5 = 30 rows).
- **Missing values**: Represented as empty string (none present).

| Column | Type | Description |
|---|---|---|
| `scale` | `str` | Single-letter bfi scale code (A, C, E, N, O). |
| `model` | `str` | Invariance model code (M0 = configural, M1 = equal thresholds, M2 = equal thresholds and loadings with free focal latent variance, M3 = equal thresholds and loadings with equal latent variances, M4 = strict invariance with equal latent variances, M5 = strict invariance with free focal latent variance). |
| `converged` | `bool` | Whether lavaan WLSMV estimation converged. |
| `post_check` | `bool` | Whether lavaan post.check passed (admissible solution). |
| `npar` | `int` | Number of free parameters. |
| `df` | `int` | Model degrees of freedom. |
| `chisq_scaled` | `float` | Scaled WLSMV chi-square test statistic. |
| `pvalue_scaled` | `float` | Scaled WLSMV chi-square p value. |
| `cfi_robust` | `float` | Robust CFI. |
| `tli_robust` | `float` | Robust TLI. |
| `rmsea_robust` | `float` | Robust RMSEA. |
| `rmsea_ci_lower_robust` | `float` | Lower bound of 90% CI for robust RMSEA. |
| `rmsea_ci_upper_robust` | `float` | Upper bound of 90% CI for robust RMSEA. |
| `srmr` | `float` | Standardized root mean square residual. |

## `wlsmv_invariance_lrt.csv`

- **Row unit**: One scaled chi-square difference test (lavTestLRT) between nested WLSMV invariance models (5 scales x 5 comparisons = 25 rows).
- **Missing values**: Represented as empty string (none present).

| Column | Type | Description |
|---|---|---|
| `scale` | `str` | Single-letter bfi scale code (A, C, E, N, O). |
| `from_model` | `str` | Less constrained model code. |
| `to_model` | `str` | More constrained model code. |
| `chisq_diff` | `float` | Scaled chi-square difference statistic. |
| `df_diff` | `int` | Difference in degrees of freedom. |
| `p_value` | `float` | Scaled chi-square difference test p value. |
| `cfi_diff` | `float` | Change in robust CFI (constrained minus less constrained). |
| `rmsea_diff` | `float` | Change in robust RMSEA (constrained minus less constrained). |

## `agreeableness_models.csv`

- **Row unit**: One WLSMV measurement model scenario for bfi Agreeableness (Aw, B, Bpsi, C, D; 5 rows).
- **Missing values**: Represented as empty string (paired B-vs-C counts are populated on row B only).

| Column | Type | Description |
|---|---|---|
| `scenario` | `str` | Model code: Aw (equal loadings and thresholds, free focal unique variances), B (partial invariance freeing A1 and A4), Bpsi (B with free focal latent variance), C (B with anchor unique variances constrained equal), D (strict invariance). |
| `nr` | `int` | Reference-group sample size (896). |
| `nf` | `int` | Focal-group sample size (1,813). |
| `D_s` | `float` | Signed scale-level dMACS. |
| `original` | `float` | Original Welch risk approximation. |
| `corrected` | `float` | Skewness-corrected Welch risk approximation. |
| `clipped` | `bool` | Whether either tail of the corrected approximation was clipped. |
| `mc_rejected` | `int` | Monte Carlo Welch rejections under fitted model with alpha = 0. |
| `mc_R` | `int` | Total Monte Carlo replications (100,000). |
| `paired_B_only` | `int` | Paired MC replications rejecting under B only (row B only). |
| `paired_C_only` | `int` | Paired MC replications rejecting under C only (row B only). |
| `paired_both` | `int` | Paired MC replications rejecting under both B and C (row B only). |
| `paired_neither` | `int` | Paired MC replications rejecting under neither B nor C (row B only). |

## `agreeableness_model_fits.csv`

- **Row unit**: One WLSMV model fit summary for bfi Agreeableness (M0, M3, B, Bpsi; 4 rows).
- **Missing values**: Represented as empty string (none present).

| Column | Type | Description |
|---|---|---|
| `model` | `str` | Model code (M0, M3, B, or Bpsi). |
| `chisq_scaled` | `float` | Scaled WLSMV chi-square statistic. |
| `df` | `int` | Degrees of freedom. |
| `pvalue_scaled` | `float` | Scaled chi-square p value. |
| `cfi_robust` | `float` | Robust CFI. |
| `tli_robust` | `float` | Robust TLI. |
| `rmsea_robust` | `float` | Robust RMSEA. |
| `rmsea_ci_lower_robust` | `float` | Lower bound of 90% CI for robust RMSEA. |
| `rmsea_ci_upper_robust` | `float` | Upper bound of 90% CI for robust RMSEA. |
| `srmr` | `float` | Standardized root mean square residual. |

## `wlsmv_plugin_conditions.csv`

- **Row unit**: One condition from the lavaan WLSMV plug-in risk accuracy study (8 conditions: 6 equal-measurement + 2 partial-invariance Model B).
- **Missing values**: Represented as empty string (none present).

| Column | Type | Description |
|---|---|---|
| `condition` | `int` | Condition identifier (0..7). |
| `scenario` | `str` | Generating model label (Agreeableness, Conscientiousness, Agreeableness_null, or Model_B). |
| `model_type` | `str` | Measurement constraint type ('equal' or 'partial'). |
| `nr` | `int` | Reference-group sample size. |
| `nf` | `int` | Focal-group sample size. |
| `truth_approximation` | `float` | True-parameter corrected risk approximation. |
| `truth_mc_rejections` | `int` | Monte Carlo Welch rejections under true generating parameters. |
| `truth_mc_trials` | `int` | Total Monte Carlo trials under true generating parameters (1,000,000). |

## `wlsmv_plugin_datasets.csv`

- **Row unit**: One simulated dataset from the lavaan WLSMV plug-in risk accuracy study (8 conditions x 500 replications = 4,000 rows).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `condition` | `int` | Condition identifier (0..7). |
| `replication` | `int` | Zero-based replication index within condition (0..499). |
| `category` | `str` | Mutually exclusive fit/outcome classification ('usable' for all 4,000 rows). |
| `converged` | `bool` | Whether lavaan WLSMV converged. |
| `post_check` | `bool` | Whether lavaan post.check passed. |
| `extract_ok` | `bool` | Whether parameter extraction succeeded. |
| `D_s` | `float` | Estimated signed scale-level dMACS. |
| `corrected` | `float` | Plug-in skewness-corrected risk estimate. |
| `interval_status` | `str` | Availability status of 95% delta-method interval ('Available' for all 4,000 rows). |
| `interval_lower` | `float` | Lower endpoint of 95% delta-method interval. |
| `interval_upper` | `float` | Upper endpoint of 95% delta-method interval. |
| `interval_se` | `float` | Delta-method standard error on the risk scale. |

## `interval_comparison_conditions.csv`

- **Row unit**: One condition from the three-interval comparison study (8 WLSMV + 6 ML = 14 rows).
- **Missing values**: Represented as empty string (none present).

| Column | Type | Description |
|---|---|---|
| `condition` | `int` | Condition identifier (0..7 WLSMV, 8..13 ML). |
| `fit_method` | `str` | Estimation method ('WLSMV' or 'ML'). |
| `scenario` | `str` | Generating model label. |
| `group_sizes` | `str` | Group-size regime ('observed' or '300_300'). |
| `nr` | `int` | Reference-group sample size. |
| `nf` | `int` | Focal-group sample size. |
| `truth_approximation` | `float` | True-parameter corrected risk approximation. |
| `truth_mc_rejections` | `int` | Monte Carlo Welch rejections under true generating parameters. |
| `truth_mc_trials` | `int` | Total Monte Carlo trials under true generating parameters (1,000,000). |

## `interval_comparison_replications.csv`

- **Row unit**: One simulated dataset from the three-interval comparison study (14 conditions x 500 replications = 7,000 rows).
- **Missing values**: Represented as empty string (`interval_a_*` columns are populated only for ML conditions 8..13; they are retained alongside `d1_*` because numerical-differentiation differences between the C++ core and pure-Python reference reach 8.07e-12 > 1e-12, while coverage and rounded widths are identical).

| Column | Type | Description |
|---|---|---|
| `condition` | `int` | Condition identifier (0..13). |
| `replication` | `int` | Zero-based replication index within condition (0..499). |
| `fit_method` | `str` | Estimation method ('WLSMV' or 'ML'). |
| `pre_class` | `str` | Pre-interval fit classification ('usable_fit' for all 7,000 rows). |
| `d1_status` | `str` | Availability status of first-order delta interval D1. |
| `d1_point` | `float` | Point risk estimate for D1. |
| `d1_lo` | `float` | Lower endpoint of 95% D1 interval. |
| `d1_hi` | `float` | Upper endpoint of 95% D1 interval. |
| `d1_cpu_s` | `float` | CPU time in seconds for D1 computation. |
| `d2_status` | `str` | Availability status of second-order delta interval D2. |
| `d2_point` | `float` | Bias-adjusted point estimate (center on probability scale) for D2. |
| `d2_lo` | `float` | Lower endpoint of 95% D2 interval. |
| `d2_hi` | `float` | Upper endpoint of 95% D2 interval. |
| `d2_cpu_s` | `float` | CPU time in seconds for D2 computation. |
| `ps_status` | `str` | Availability status of parameter-sampling interval PS (2,000 draws). |
| `ps_point` | `float` | Median sampled risk for PS. |
| `ps_lo` | `float` | Lower endpoint (2.5th percentile) of 95% PS interval. |
| `ps_hi` | `float` | Upper endpoint (97.5th percentile) of 95% PS interval. |
| `ps_cpu_s` | `float` | CPU time in seconds for PS computation. |
| `interval_a_status` | `str` | Availability status of ML reference delta interval (ML conditions 8..13 only). |
| `interval_a_point` | `float` | Point estimate for ML reference delta interval (ML conditions 8..13 only). |
| `interval_a_lo` | `float` | Lower endpoint for ML reference delta interval (ML conditions 8..13 only). |
| `interval_a_hi` | `float` | Upper endpoint for ML reference delta interval (ML conditions 8..13 only). |
