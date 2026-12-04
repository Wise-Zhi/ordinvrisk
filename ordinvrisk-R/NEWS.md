# ordinvrisk 1.1.1

- Corrected the delta-interval coordinates for lavaan fits with shared parameter
  labels, including fits in 1.1.0 with a freely estimated focal latent variance.
- Restored delta intervals for fits with group-specific loadings or thresholds.
- Help pages describe group-specific loadings and thresholds; computations are unchanged.

# ordinvrisk 1.1.0

- Parameters and JSON accept optional focal loadings and thresholds.
  Effective focal loadings are scaled by the square root of psi. Diagnostics
  include preset warnings for loading ratios outside [0.7, 1.3] or
  standardized threshold differences above 0.4.
- The Welch baseline equalizes residual variances and retains other parameters.
- lavaan extraction permits a freely estimated focal mean. A freely estimated
  focal variance requires an across-group loading equality constraint.
