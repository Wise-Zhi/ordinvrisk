# ordinvrisk 1.1.3

- The validated-range flag now follows the design of the validation grids: designs with a focal group larger than the reference group, or with n_r outside [30, 1000], are flagged as outside the validated range. The simulation archive supplies the likelihood fits for Study 19, and the documentation clarifies how to interpret `delta_risk`.

# ordinvrisk 1.1.2

- Diagnostics now always report `E_min`, the smallest expected category count, and a `failure_flag` that is set when `E_min` < 2 or the corrected approximation is truncated; a warning recommends `mc_check()` in these cases.
- A focal latent variance other than 1 is reported as outside the validated range.
- `pooled_risk()` and `dmacs_scale()` raise the same error as `evaluate()` when a sum-score variance is zero.
- Internal module names and code comments were revised.

# ordinvrisk 1.1.1

- Corrected the delta-interval coordinates for lavaan fits with shared parameter
  labels, including fits in 1.1.0 with a freely estimated focal latent variance.
- Restored delta intervals for fits with group-specific loadings or thresholds.
- Help pages describe group-specific loadings and thresholds.

# ordinvrisk 1.1.0

- Parameters and JSON accept optional focal loadings and thresholds.
  Effective focal loadings are scaled by the square root of psi. Diagnostics
  include preset warnings for loading ratios outside [0.7, 1.3] or
  standardized threshold differences above 0.4.
- The Welch baseline equalizes residual variances and retains other parameters.
- lavaan extraction permits a freely estimated focal mean. A freely estimated
  focal variance requires an across-group loading equality constraint.
