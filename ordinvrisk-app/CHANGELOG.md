# OrdInvRisk 1.1.3

- The validated-range flag now follows the design of the validation grids: designs with a focal group larger than the reference group, or with n_r outside [30, 1000], are flagged as outside the validated range. The simulation archive supplies the likelihood fits for Study 19, and the documentation clarifies how to interpret `delta_risk`.

# OrdInvRisk 1.1.2

- Diagnostics now always report `E_min`, the smallest expected category count, and a `failure_flag` that is set when `E_min` < 2 or the corrected approximation is truncated; a warning recommends `mc_check()` in these cases.
- A focal latent variance other than 1 is reported as outside the validated range.
- `pooled_risk()` and `dmacs_scale()` raise the same error as `evaluate()` when a sum-score variance is zero.
- Internal module names and code comments were revised.

# OrdInvRisk 1.1.1

- Updated the explanation of signed score impact (D_s) in the web application.
- Package data files are included in built distributions.

# OrdInvRisk 1.1.0

- Parameter objects and web JSON uploads accept optional focal loadings and
  thresholds. Python scales focal loadings by the square root of psi. The
  web application uses unit focal variance.
- The Welch baseline equalizes residual variances and retains other parameters.
  Group-specific diagnostics include preset warnings for loading ratios
  outside [0.7, 1.3] or standardized threshold differences above 0.4.
- The R lavaan interface accepts a freely estimated focal mean. A freely
  estimated focal variance requires an across-group loading equality constraint.
