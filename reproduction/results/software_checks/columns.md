# Column Definitions: `software_checks/`

## `r_python_regression.csv`

- **Row unit**: One parameter-set suite from the R-vs-Python cross-implementation regression check (7 suites, 625 conditions total).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `parameter_set` | `str` | Name of the regression test suite (`equal_groups`, `full_design`, `calibration`, `bfi`, `holdout`, `new_holdout`, `difficult`). |
| `retained` | `int` | Number of conditions retained in this suite. |
| `expected_quantities` | `int` | Expected number of compared quantities. |
| `actual_quantities` | `int` | Actual number of compared quantities. |
| `consistent` | `bool` | Whether all compared quantities agreed within tolerance (1e-9). |
| `max_absolute` | `float` | Maximum absolute difference between R and Python implementations. |
| `max_relative` | `float` | Maximum relative difference between R and Python implementations. |

## `tutorial_examples.csv`

- **Row unit**: One raw output quantity from the software tutorial examples in Section 6 (24 rows).
- **Missing values**: Represented as empty string.

| Column | Type | Description |
|---|---|---|
| `example` | `str` | Tutorial example identifier (sec6_1_python, sec6_1_cross_lang, sec6_2_lavaan_r, sec6_3_bfi_python). |
| `quantity` | `str` | Name of the output quantity. |
| `value` | `float` | Raw numeric output value. |
