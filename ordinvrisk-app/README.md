# OrdInvRisk

Probit–normal ordinal total-score noninvariance risk. Version **1.1.3**.

The Python package and its release tests were run on Windows, macOS and Linux (GitHub Actions runners, Python 3.12); the web application interface was run on Windows 11 only.

The packages support Welch and pooled-variance t tests. D_u is reported when both groups have identical loadings and thresholds and the focal latent variance is one. The Welch result includes a residual-invariance risk baseline and the risk difference. Its diagnostics report tail clipping, the minimum category probability, each group's sum-score variance and skewness, and any dimensions outside the validated range.

## What you can compute

| Starting point | Items and response options | Risk point estimate | Interval |
|---|---|---|---|
| Parameters: Python `evaluate`, R `evaluate`, or Manual entry in the web application | any number of items and response options, with the same number of options for every item (web form: 1–40 items, 2–10 options) | yes | no (no estimation) |
| A two-group, single-factor lavaan fit (R) | any number of items and response options, with the same number of options for every item and all options observed in both groups; the model must be identified | yes | 95% delta interval when available |
| Raw data with the built-in demonstration fitter (Python `fit_m1`, or Data file in the web application) | five items, six response options | yes | 95% delta interval |

The calculations accept these inputs. The accuracy of the risk approximations has been checked only for the designs listed under Scope and limitations, and the built-in fitter only for five items with six options.

## Run the local web app

Run these commands from the directory that contains `app.py` in your Python 3.12 environment. The repository's `constraints.txt` lists tested dependency versions. It is optional.

Install the local package and its web dependencies with `python -m pip install '.[app]'`.
Start the app with `python -B -m shiny run --host 127.0.0.1 --port 8000 app.py`.
Use `python3` in place of `python` if that is the name of your Python 3.12 executable.

Open `http://127.0.0.1:8000` in your browser. Keep the application bound to localhost.

## Start here: risk from parameters (any number of items and response options)

`lambda` is a length-J vector of strictly positive loadings. `tau` is J by C−1
and each row must be strictly increasing; C≥2. `theta_r` and `theta_f` are
length-J **residual variances**, not standard deviations. `theta_r` defaults to
ones. `alpha` is the focal latent mean relative to a reference mean of zero;
the reference latent variance is one. The optional `psi` sets the focal latent variance and defaults to one. The web application supports only `psi = 1`. Only `link="probit"` and
`distribution="normal"` are supported. All entries must be finite.

`lambda` and `tau` apply to the reference group. Supply `lambda_f` and
`tau_f` for the focal group on the same theta scale, with the same dimensions
and validation rules. Each omitted key defaults to its reference counterpart.
The effective focal loading is `lambda_f * sqrt(psi)`. The Welch
`baseline` sets `theta_f = theta_r` while retaining both groups' loadings,
thresholds and latent variances. `delta_risk` subtracts that baseline from
`corrected`. When loadings and thresholds are equal across groups, both groups' latent responses share one scale and `delta_risk` can be read as the contribution of the unique-variance difference. With group-specific loadings or thresholds, the scale of the focal latent responses is set by the identification constraints, and `delta_risk` is a counterfactual difference under the parameterization supplied rather than a unique decomposition.
To assess a loading or threshold difference, specify a separate counterfactual.

Both `evaluate()` and `pooled_risk()` report `E_min`, the smallest expected
category count across items, categories and groups. The stress-test diagnostic
`failure_flag` is true when `E_min < 2` or the corrected approximation is clipped.
`in_validated_range` independently checks each dimension of the validation grid.
A focal latent variance other than 1 is outside that range. A warning recommends
`mc_check()` when the failure flag is true.

Two preset warning bounds apply item by item: `lambda_f / lambda` must be within [0.7, 1.3], and
`abs(tau_f - tau) / sqrt(lambda**2 + theta_r)` must be at most 0.4.
Exceeding either bound triggers a recommendation to verify with `mc_check()`.

```python
from ordinvrisk import (
    evaluate, total_score_moments, dmacs_scale,
    calibration_K, tolerable_D, mc_check,
)

params = {
    "lambda": [.7] * 10,
    "tau": [[-1.6, -.8, 0., .9]] * 10,
    "theta_r": [1.] * 10,
    "theta_f": [1.6] * 3 + [1.] * 7,
    "alpha": 0.,
}
print(total_score_moments(params, "r"))  # mean, variance, k3 of score 1..C
print(total_score_moments(params, "f"))  # supplied alpha is used here
risk = evaluate(params, 250, 180)
print(risk)
print(dmacs_scale(params))               # signed D_s; unsigned D_u
print(calibration_K(risk["D_s"], 250, 180))
print(tolerable_D(250, 180, .10))
print(mc_check(params, 250, 180, R=1000, seed=20261167))
```

This is an artificial example, not an empirical estimate, and not evidence that
this design was validated. In the application, enter item properties in the table
and group sizes, or upload the five-item, six-option artificial example in
`examples/parameters.json`.
The JSON schema is `{ "params": { ... }, "n_r": 100, "n_f": 50 }`; a bare
parameter object is also accepted, with sample sizes taken from the form.
The page shows D_s, D_u, K, original and corrected risk, and a D_tol curve
with an accessible data table. The MC button performs a separate numerical
check after a valid calculation.

All **risk** functions, including MC, deliberately set **alpha=0**. They describe
total-score Welch rejection under equal latent means; they do not test the
observed latent mean difference. `total_score_moments` uses the supplied alpha.
MC uses the probit-normal generator, independent per-repeat PCG64 substreams,
two-sided Welch testing at .05, and a **99% Wilson interval for the MC
rejection fraction**. An explicit list of R SeedSequences can reproduce a
fixed seed subtree. Arbitrary reference residual variances are expressed in
reference residual units before calling the generator.

Use `params_from_standardized` with reference-group delta-scale loadings and thresholds to construct theta-parameterized inputs.

```python
from ordinvrisk import evaluate

params = {
    "lambda": [.7] * 5,
    "tau": [[-.5, .6]] * 5,
    "theta_f": [1.2] * 5,
    "lambda_f": [.75] + [.7] * 4,
    "tau_f": [[-.4, .7]] + [[-.5, .6]] * 4,
}
out = evaluate(params, 100, 100)
assert out["D_u"] is None and out["diagnostics"]["E_min"] > 0
assert out["delta_risk"] == out["corrected"] - out["baseline"]
print(out["D_u_note"])
```

## Pooled-variance t risk and focal latent variance (`psi`)

`pooled_risk(params, n_r, n_f)` approximates the two-sided .05 rejection rate
of a pooled-variance two-sample *t* test. It returns five values:

- `original`: equal-variance noncentral-*t* approximation.
- `rescaled`: variance-rescaled Satterthwaite normal approximation (**recommended**).
- `edgeworth`: `rescaled` plus first- and second-order non-normal cumulant terms (for reference only).
- `h`: ratio of the pooled-variance standard error to the actual standard error of the mean difference.
- `df_effective`: Satterthwaite effective degrees of freedom.

`evaluate`, `total_score_moments`, `mc_check`, and `pooled_risk` also accept an
optional positive finite `params["psi"]` for the focal-group latent variance
(default `1.0`, while the reference latent variance remains `1.0`). When
`psi != 1`, focal loadings are scaled by `sqrt(psi)`, `D_u` is returned as
`None`, and `D_u_note` states that `D_u` has no unique definition under unequal
latent variances.

The local web application computes Welch risk with `psi = 1` only.
The R lavaan interface accepts a free focal latent mean, sets it to zero for
risk, and uses the fitted thresholds. A free focal latent variance requires
at least one loading constrained equal across groups.

```python
from ordinvrisk import evaluate, pooled_risk

params_psi = {
    "lambda": [.7] * 10,
    "tau": [[-1.6, -.8, 0., .9]] * 10,
    "theta_r": [1.] * 10,
    "theta_f": [1.6] * 3 + [1.] * 7,
    "alpha": 0.,
    "psi": 1.2,
}
print(pooled_risk(params_psi, 250, 180))  # use "rescaled" as the recommended value
print(evaluate(params_psi, 250, 180))     # D_u is None with D_u_note when psi != 1
```

## Quick start (no math needed)

1. Open the local page. Expand **How to use this tool** and click **Load example**.
   This loads an artificial five-item, six-option scale and group sizes of 100 and 50.
2. Click **Calculate**. Read the first sentence in Results. It describes an approximate
   probability of a significant total-score difference if the latent means were equal.
3. For your own scale, select **Manual entry**, enter **Number of items (J)** and
   **Response options per item (C)**, then enter each item's properties. Choose a response
   pattern to generate thresholds, or **Edit manually** to supply your own cut points.
   Enter both group sizes and click **Calculate**. These inputs need a plausible
   measurement model; ordinary item response percentages are not loadings or thresholds.

![Example calculation at 375 pixels](docs/example-375.png)

The table can scroll horizontally on a narrow screen. It keeps all item properties
available. The example is illustrative and is not evidence that this design is validated.

![Forty-item table at 375 pixels](docs/forty-items-375.png)

**Parameter file** accepts optional `lambda_f` and `tau_f` for the focal group.
The result explains when group differences make D_u unavailable. The web tool
uses `psi = 1`, and manual entry takes a single set of loadings and thresholds.
Group sizes in a wrapped file override the form. **Data file** uses one row per person, five integer
response columns scored 1 through 6, and a group column with exactly two groups.
Choose the item columns, group column and reference group. Select reversed items or
upload a dictionary with item names in its first column and a `Keying` column of
-1 (reverse) or 1 (keep). Reversal uses `C + 1 - x`, once per selected item even when
specified both ways. Do not reverse the CSV beforehand. Incomplete item rows are
removed for this scale; missing group labels are errors. Data fitting counts the
remaining people and can take time because it uses ten fixed starting points.

### Response pattern formulas

For each item, for k = 1, ..., C - 1, use
`tau[k] = round(3.6 * (k / C - 0.5) + shift, 12)`.
Symmetric uses `shift = 0`; shifted toward higher responses uses `shift = -0.5`;
shifted toward lower responses uses `shift = 0.5`. Lower thresholds make higher
response categories easier to reach under the same underlying response distribution.
Edit manually retains editable cut points and initially uses the symmetric formula,
except that the five-item, six-option example starts with its supplied thresholds.
Each item has C - 1 cut points, not observed category frequencies.

**Loading (λ)** describes how strongly the item reflects the trait (typical values
0.4–0.8). **Residual variance, reference group (θ_r)** and **Residual variance,
focal group (θ_f)** are absolute variances: how much of the item's response is
unrelated to the trait in that group. Equal values mean no difference in item noise;
a larger value means noisier responses in that group. The reference default is 1.

## Reading the results

The first sentence reports both group sizes and the corrected approximate risk as
a percentage with three significant digits, compared with the nominal 5% level.
The numeric table reports probabilities as fractions (0.10 means 10%). A risk above
5% means the model predicts more significant observed total-score differences than
the nominal level under equal latent means; it does not establish that real groups
have equal latent means or diagnose the source of any observed difference.

- **Signed score impact (D_s)**: A signed standardized summary of item response differences. Positive and negative item effects can cancel.
- **Unsigned score impact (D_u)**: An unsigned summary of item response differences; it does not have the calibration interpretation of the signed summary.
- **Calibrated risk (K)**: A calibration approximation based on the signed score impact and group sizes; it ignores differences in item noise patterns, skewness and item structure.
- **Original approximate risk (original)**: The original model-based approximate rejection probability for a two-sided Welch test at 5%, assuming equal latent means.
- **Corrected approximate risk (corrected)**: The corrected model-based approximate rejection probability for a two-sided Welch test at 5%, assuming equal latent means.
- **Tolerable signed impact (D_tol)**: the largest |D_s| at which the calibrated risk K stays at or below 10% for these group sizes (K ignores differences in item noise patterns, skewness and item structure)

- **95% delta intervals**: reflect the estimation uncertainty of the fitted parameters only, excluding
  approximation error and model misspecification. Manual and parameter-file inputs
  have no observed information matrix, so these intervals are unavailable.
- **Monte Carlo check**: simulated rejection fraction for a two-sided Welch test at
  5% with equal latent means, plus a 99% Wilson interval for simulation uncertainty.
  Increase the repeat count for a more precise simulation estimate; it does not
  repair an inappropriate model.
- **Tolerable impact curve**: the calibrated boundary at risk 10% while keeping the
  current ratio of group sizes. Expand View curve values for the underlying numbers.

## When not to use it

Do not use this tool to test a real latent mean difference, to diagnose model
misspecification, or to claim validity outside the checked designs. It assumes
probit responses, normal latent distributions, local independence, two groups,
and unit latent variances in the web app. The built-in fitter uses invariant
loadings and thresholds. All risk calculations
set latent means equal. See Scope and limitations for the sealed grid. In particular,
CSV fitting is validated only for five items and six response options. Point estimates
ignore parameter uncertainty; delta intervals do not cover model or approximation
error. The parametric bootstrap reported in the manuscript is not used.

## Common errors and what to do

| Message | What to check |
|---|---|
| Number of items must be an integer from 1 to 40. | Count the items in this scale and enter an integer in range. |
| Response options per item must be an integer from 2 to 10. | Count all ordered response categories, including the endpoints. |
| Thresholds must be strictly increasing within each item. | Enter C - 1 numeric cut points, in ascending order. |
| Each residual variance must be greater than zero. | Enter absolute positive variances, not differences or ratios. |
| Choose a file with a .json extension. | Select a parameter JSON file; a CSV belongs in Data file mode. |
| The CSV is missing a required item or group column. | Select an existing group column and all five item columns. |
| The fit did not meet the required convergence or curvature checks. | Check coding and model suitability; failed fits produce no risk values. |
| The calculation could not be completed with these inputs. Please check the values and try again. | Recheck values and input format. The local execution audit retains the underlying message. |

## Built-in demonstration fitter for raw data (five items, six options only)

Select five item columns, a two-level group column, the reference group,
and C=6. Either mark reverse-scored items or upload a dictionary whose first
column indexes item names and whose `Keying` column contains −1 or 1.
Reversed items use C+1−x. The union of the checkboxes and Keying=−1 is
reversed once. Missing items are removed listwise within the selected scale;
missing group labels are errors. Noninteger/out-of-range items, missing columns,
fewer than two people in a group, or a group count other than two are errors.
Other J or C values are explicitly **unvalidated** and rejected by fitting.

For the bfi agreeableness example, `bfi.csv` and `bfi_dictionary.csv` are provided in `reproduction/data/` at the root of the repository. Choose
A1–A5 and gender, reference gender=1, and supply its scoring dictionary
`reproduction/data/bfi_dictionary.csv`. A1 is reversed by this dictionary.
Do not reverse the CSV beforehand as well as in the tool. Run the Python example below from the root of the repository:

```python
import pandas as pd
from ordinvrisk import fit_m1, risk_interval_delta

data = pd.read_csv("reproduction/data/bfi.csv", index_col=0)
fit = fit_m1(data, ["A1", "A2", "A3", "A4", "A5"], "gender",
             reference=1, keying="reproduction/data/bfi_dictionary.csv")
if fit["status"] == "Available":
    print(fit["risk"])
    ci = risk_interval_delta(fit)
    if ci["label"] == "Available":
        print(ci["outputs"]["corrected"]["interval"])
    else:
        print(ci["reason"])
else:
    print(fit["status"], fit.get("reason", ""))
```

The built-in fitter uses ten fixed starting points, numerical optimization with
quadrature refinement, and gradient and observed-information diagnostics. Starts are separate hidden
subprocesses on Windows, with single-threaded BLAS. A usable fit requires
optimizer success, maximum absolute centered gradient ≤1e−3, at least three
starts within 1e−4 of the best log likelihood, and no wrong curvature under
the 1e−6 relative eigenvalue rule. Near-singular information leaves a
point risk usable but makes the delta interval unavailable. Failed estimation
returns an estimation-failed status and does not contain risk. Every unavailable delta
result has an unavailable label and a reason; manually entered parameters have
no observed information and therefore no delta interval.

Fitting deletes the temporary individual-response `input.json` after success or failure. Per-start outputs and logs remain in `os.path.join(tempfile.gettempdir(), "ordinvrisk_work")` by default. Set `ORDINVRISK_WORKDIR` or pass `work_dir` to change the fit location. The app writes submission and message logs in `.ordinvrisk/` one level above `app.py` by default. Set `ORDINVRISK_ROOT` to choose another base directory.

## Scope and limitations

The sealed grid used C∈{2,3,5,7}, J∈{5,10,20}, constant λ=.6 or arithmetic
λ=.4–.8; θ_r∈{.64,1}; variance ratios∈{.25,.5,1.5625,2.25,4} on the first
p∈{1,round(.3J),J} items; threshold shifts∈{0,.5,1,−1}; n_r∈{30,100,300,1000};
n_f/n_r∈{.5,1}. The five bfi scales separately validate J=5, C=6 estimation.
Supporting arbitrary arrays for calculation does not establish validity
outside these checks. Small unequal groups call for the corrected approximation
and a design-specific MC check. K is a calibration approximation based on D_s;
D_tol solves K(D)=e and is not a separately MC-validated boundary at every point.
D_u does not share D_s's calibration interpretation.

The model assumes local independence, probit links and normal latent variables.
The validation grids for the equal-measurement model used common loadings and thresholds across groups.
Misspecifying the link or latent distribution can change risk. This software does not correct or
diagnose misspecification. Plug-in point estimates ignore parameter uncertainty.
Delta-method intervals invert the full 36-coordinate observed information before
removing alpha and use a logit construction for the three probability
functions and Wald intervals for D_s/D_u. The lower bound for D_u is truncated at zero. They quantify **fitted-parameter
estimation uncertainty of the approximation**, excluding approximation error
and model misspecification; they are not direct intervals for the true rejection
probability. The parametric bootstrap reported in the manuscript is not
included in the package.

## Citation

Cite OrdInvRisk 1.1.3 and the associated manuscript.

## License

MIT (code); CC BY 4.0 (documentation and screenshots); see LICENSE.md
