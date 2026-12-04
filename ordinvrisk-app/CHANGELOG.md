# OrdInvRisk 1.1.1

- Updated the explanation of signed score impact (D_s) in the web application. Calculations are unchanged.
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
