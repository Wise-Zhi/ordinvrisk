# Column Definitions: `appendix_c/`

## `binary_worst_threshold_params.csv`

- **Row unit**: One curve specification for the closed-form binary-item worst-threshold analysis in Appendix C / Figure C1 (4 curves).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `lambda_j` | `float` | Factor loading of the binary item. |
| `theta_r` | `float` | Reference-group unique variance. |
| `theta_f_over_theta_r` | `float` | Ratio of focal to reference unique variance. |
| `tau_min` | `float` | Lower end of the threshold grid. |
| `tau_max` | `float` | Upper end of the threshold grid. |
| `tau_step` | `float` | Increment of the threshold grid. |
