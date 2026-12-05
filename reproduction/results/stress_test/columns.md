# Column Definitions: `stress_test/`

## `difficult_conditions.csv`

- **Row unit**: One deliberately difficult condition from the 228-condition stress test (108 short-scale exact-enumeration conditions + 120 multi-item Monte Carlo conditions).
- **Missing values**: Represented as empty string (`source_grid_id` is empty for `exact_short` conditions; `exact_welch` and `exact_pooled` are empty for `mc_multi` conditions).

| Column | Type | Description |
|---|---|---|
| `condition_index` | `int` | Condition identifier (0..107 for `exact_short`, 108..227 for `mc_multi`). |
| `subset` | `str` | Subset label ('exact_short' for 1-2 items with exact enumeration; 'mc_multi' for 3-10 items with Monte Carlo reference). |
| `source_grid_id` | `int` | Original grid index in the 486-condition multi-item stress grid (`mc_multi` only). |
| `J` | `int` | Number of items. |
| `C` | `int` | Number of response categories per item. |
| `profile` | `str` | Threshold profile ('rare', 'moderate', 'symmetric', or 'alternating'). |
| `ratio_pattern` | `str` | Focal unique-variance pattern. |
| `nr` | `int` | Reference-group sample size. |
| `nf` | `int` | Focal-group sample size. |
| `loading` | `float` | Item factor loading (0.6 or 1.5). |
| `D_s` | `float` | Signed scale-level dMACS. |
| `original_welch` | `float` | Original Welch risk approximation. |
| `corrected_welch` | `float` | Skewness-corrected Welch risk approximation (tail-clipped). |
| `corrected_sumclip` | `float` | Skewness-corrected Welch risk approximation (sum-then-clip variant). |
| `original_pooled` | `float` | Original pooled-t risk approximation. |
| `rescaled_pooled` | `float` | Rescaled Satterthwaite pooled-t risk approximation. |
| `edgeworth_pooled` | `float` | Edgeworth pooled-t risk approximation. |
| `clipped` | `bool` | Whether either tail of `corrected_welch` was clipped to [0, 1]. |
| `cat_prob_min_r` | `float` | Minimum marginal category probability across items and categories in the reference group. |
| `cat_prob_min_f` | `float` | Minimum marginal category probability across items and categories in the focal group. |
| `E_min` | `float` | Minimum expected category count, min(nr * cat_prob_min_r, nf * cat_prob_min_f). |
| `mc_welch_rejected` | `int` | Monte Carlo Welch rejections at nominal level .05. |
| `mc_pooled_rejected` | `int` | Monte Carlo pooled-t rejections at nominal level .05. |
| `zero_equal` | `int` | Replications with both sample variances zero and equal means. |
| `zero_unequal` | `int` | Replications with both sample variances zero and unequal means. |
| `mc_R` | `int` | Total Monte Carlo replications (10,000). |
| `exact_welch` | `float` | Exact Welch rejection probability by full enumeration (`exact_short` only). |
| `exact_pooled` | `float` | Exact pooled-t rejection probability by full enumeration (`exact_short` only). |

## `independent_conditions.csv`

- **Row unit**: One independently sampled stress-test condition used to evaluate the prespecified failure diagnostic rule (E_min < 2 or clipped; 160 rows).
- **Missing values**: Represented as empty string (none present).

| Column | Type | Description |
|---|---|---|
| `condition_index` | `int` | Condition identifier (0..159). |
| `frame_id` | `int` | Index in the 1,242-condition independent sampling frame. |
| `original_id` | `int` | Index in the 1,728-condition full factor combination grid. |
| `J` | `int` | Number of items. |
| `C` | `int` | Number of response categories per item. |
| `profile` | `str` | Threshold profile. |
| `loading` | `str` | Loading pattern ('all_0.6', 'all_1.5', or 'heterogeneous'). |
| `ratio_pattern` | `str` | Focal unique-variance pattern. |
| `nr` | `int` | Reference-group sample size. |
| `nf` | `int` | Focal-group sample size. |
| `original_welch` | `float` | Original Welch risk approximation. |
| `corrected_welch` | `float` | Skewness-corrected Welch risk approximation. |
| `clipped` | `bool` | Whether either tail of `corrected_welch` was clipped to [0, 1]. |
| `cat_prob_min_r` | `float` | Minimum marginal category probability in the reference group. |
| `cat_prob_min_f` | `float` | Minimum marginal category probability in the focal group. |
| `E_min` | `float` | Minimum expected category count across items, categories, and groups. |
| `diagnostic_flag` | `bool` | Whether the prespecified failure diagnostic (E_min < 2 or clipped) flagged the condition. |
| `published_warning` | `bool` | Whether the package out-of-range/clipping warning flagged the condition. |
| `mc_welch_rejected` | `int` | Monte Carlo Welch rejections at nominal level .05. |
| `mc_R` | `int` | Total Monte Carlo replications (20,000). |
