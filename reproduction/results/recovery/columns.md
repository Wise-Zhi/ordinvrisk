# Column Definitions: `recovery/`

## `shape_summary.csv`

- **Row unit**: One configuration (shape) from the parameter-recovery study (76 configurations).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `shape` | `int` | Configuration identifier: 0–71, 73, 79, 85, 91 (76 configurations; the original numbering of the 96 planned configurations; see `simulation/code/configs/grids/recovery_shapes.json`). |
| `J` | `int` | Number of items. |
| `C` | `int` | Number of response categories. |
| `nr` | `int` | Reference-group sample size. |
| `nf` | `int` | Focal-group sample size. |
| `n_params` | `int` | Number of free model parameters. |
| `completed` | `int` | Number of completed replications (100). |
| `usable_fits` | `int` | Number of replications meeting convergence and curvature rules. |
| `clause_a` | `bool` | Whether >= 90 of 100 fits met convergence and curvature rules. |
| `clause_b` | `bool` | Whether every parameter had SE unavailable in <= 10% of usable fits. |
| `clause_c` | `bool` | Whether >= 90% of parameters met the mean bias criterion. |
| `clause_d` | `bool` | Whether >= 90% of parameters met the interval coverage criterion (>= .885). |
| `clause_e` | `bool` | Whether the plug-in risk met all three risk criteria (unavailability, coverage, bias). |
| `clause_e_unavail_ok` | `bool` | Whether risk interval was unavailable in <= 10% of usable fits. |
| `clause_e_cov_ok` | `bool` | Whether risk interval coverage was >= .885. |
| `clause_e_bias_ok` | `bool` | Whether risk absolute mean bias was within .01 + 2 SE. |
| `max_se_unavail_rate` | `float` | Maximum parameter SE unavailability proportion across parameters. |
| `b_fail_params` | `int` | Count of parameters failing clause b. |
| `c_fail_params` | `int` | Count of parameters failing clause c. |
| `d_fail_params` | `int` | Count of parameters failing clause d. |
| `risk_available_count` | `int` | Number of usable fits with an available risk interval. |
| `risk_mean_bias` | `float` | Mean bias of plug-in corrected risk relative to generating-parameter truth. |
| `risk_se` | `float` | Standard error of the mean risk bias. |
| `risk_rmse` | `float` | Root mean squared error of plug-in corrected risk. |
| `risk_coverage` | `float` | Empirical coverage of the 95% delta-method interval for the corrected risk. |
| `risk_numerical_failure_count` | `int` | Number of usable fits with a numerical failure during risk calculation. |

## `replications.csv`

- **Row unit**: One replication from the parameter-recovery study (76 configurations x 100 replications = 7,600 rows).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `shape` | `int` | Configuration identifier: 0–71, 73, 79, 85, 91 (76 configurations; the original numbering of the 96 planned configurations; see `simulation/code/configs/grids/recovery_shapes.json`). |
| `replication` | `int` | Zero-based replication index within configuration (0..99). |
| `J` | `int` | Number of items. |
| `C` | `int` | Number of response categories. |
| `nr` | `int` | Reference-group sample size. |
| `nf` | `int` | Focal-group sample size. |
| `satisfies_rules` | `bool` | Whether the fitted model met convergence and curvature rules. |
| `risk_available` | `bool` | Whether the plug-in corrected risk and delta-method interval were available. |
| `risk_numerical_failure` | `bool` | Whether a numerical failure occurred during risk calculation. |
| `risk_truth` | `float` | True corrected approximation at the generating parameters. |
| `risk_point` | `float` | Plug-in corrected risk estimate (empty if unavailable). |
| `risk_ci_lo` | `float` | Lower endpoint of the 95% delta-method interval (empty if unavailable). |
| `risk_ci_hi` | `float` | Upper endpoint of the 95% delta-method interval (empty if unavailable). |
