# OrdInvRisk for R

This package asks: how often could a total-score Welch test reject
equal group means when the latent means are equal, but residual variances differ?
It supplies numerical approximations and an independent Monte Carlo check.

Use this package for locally independent ordinal items with a probit link,
normal latent variables of variance one, positive loadings, invariant loadings
and thresholds, and positive residual variances. There are exactly two groups.
The package calculates risks from parameters. It does not fit its own model or
provide delta intervals.

## What you can compute

| Starting point | Items and response options | Risk point estimate | Interval |
|---|---|---|---|
| Parameters: Python `evaluate`, R `evaluate`, or Manual entry in the web application | any number of items and response options, with the same number of options for every item (web form: 1–40 items, 2–10 options) | yes | no (no estimation) |
| A two-group, single-factor lavaan fit (R) | any number of items and response options, with the same number of options for every item and all options observed in both groups; the model must be identified | yes | no |

The calculations accept these inputs.

R CMD check passes with and without lavaan on Windows, macOS and Linux (GitHub Actions runners, R 4.6.2).

## Install a local source archive

To build and install from the source directory's parent, run these commands.

PowerShell

```powershell
[Console]::OutputEncoding=[System.Text.Encoding]::UTF8; R.exe CMD build ordinvrisk-R
[Console]::OutputEncoding=[System.Text.Encoding]::UTF8; R.exe CMD INSTALL ordinvrisk_0.1.0.tar.gz
```

bash (macOS / Linux; tested on windows-latest, macos-latest, and ubuntu-latest in `.github/workflows/cross-platform.yml`)

```bash
R CMD build ordinvrisk-R
R CMD INSTALL ordinvrisk_0.1.0.tar.gz
```

To install an existing archive from a running R session:

```r
archive <- "ordinvrisk_0.1.0.tar.gz"
if (file.exists(archive)) install.packages(archive, repos = NULL, type = "source")
```

The core uses only packages supplied with R. The lavaan interface is optional;
install lavaan separately in your own environment if you need it.

## Quick start A: from parameters (any number of items and response options)

This is an artificial example, not an empirical estimate, and not evidence that
this design was validated. It uses the same parameters as the Python README
example. A row of `tau` contains one item's ordered thresholds. `theta_r` and
`theta_f` contain residual **variances**, not standard deviations. Items are
scored 1 through C.

```r
library(ordinvrisk)
params <- list(
  lambda = rep(.7, 10),
  tau = matrix(rep(c(-1.6, -.8, 0, .9), each = 10), 10, 4),
  theta_r = rep(1, 10),
  theta_f = c(rep(1.6, 3), rep(1, 7)),
  alpha = 0
)
total_score_moments(params, "r")
total_score_moments(params, "f")
risk <- evaluate(params, n_r = 250, n_f = 180)
print(risk)
dmacs_scale(params)
calibration_K(risk$D_s, 250, 180)
tolerable_D(250, 180, e = .10)
mc_check(params, 250, 180, R = 1000, seed = 704)
```

`mean` is the expected sum score; `variance` is its spread squared; `k3` is its
third central moment, used by the correction. `D_s` is the signed difference
between focal and reference conditional expected scores, averaged over the
common latent distribution and divided by the pooled total-score standard
deviation. `D_u` uses the square root of the average squared conditional
difference instead, so it cannot cancel positive and negative differences.
`K` is a calibration approximation based on `D_s`. `original` is the baseline
Welch rejection approximation. `corrected` adds the skewness correction.
`D_tol` is the nonnegative `D_s` boundary at calibration probability .10.
All probabilities refer to a two-sided Welch test at significance .05.

All risk functions, including `mc_check`, set the latent mean difference
(`alpha`) to zero. They isolate residual-variance risk under equal latent means;
they do not evaluate a supplied nonzero mean difference. Only
`total_score_moments` uses the supplied `alpha` for focal-group moments.

The MC result gives the number of rejections (`rejected`), number of repeats
(`R`), fraction (`rate`), 99% Wilson limits (`interval`), confidence level
(`confidence`), and target description (`target`). The limits quantify sampling
error of that fraction. R uses Mersenne-Twister with inversion normal draws;
its draws are reproducible with an R seed but are different from Python draws.

## Pooled-variance t risk and focal latent variance (`psi`)

`pooled_risk(params, n_r, n_f)` approximates the two-sided .05 rejection rate
of a pooled-variance two-sample *t* test. It returns five elements:

- `original`: equal-variance noncentral-*t* approximation.
- `rescaled`: variance-rescaled Satterthwaite normal approximation (**recommended**).
- `edgeworth`: `rescaled` plus first- and second-order non-normal cumulant terms (for reference only).
- `h`: variance scale factor `sqrt(v_p / v)`.
- `df_effective`: Satterthwaite effective degrees of freedom.

`evaluate`, `total_score_moments`, `mc_check`, and `pooled_risk` also accept an
optional positive finite `params$psi` for the focal-group latent variance
(default `1`, while the reference latent variance remains `1`). When
`psi != 1`, focal loadings are scaled by `sqrt(psi)`, `D_u` is returned as
`NA_real_`, and `D_u_note` states that `D_u` has no unique definition under
unequal latent variances.

The companion web application computes Welch risk with `psi = 1` only.

```r
library(ordinvrisk)
params_psi <- list(
  lambda = rep(.7, 10),
  tau = matrix(rep(c(-1.6, -.8, 0, .9), each = 10), 10, 4),
  theta_r = rep(1, 10),
  theta_f = c(rep(1.6, 3), rep(1, 7)),
  alpha = 0,
  psi = 1.2
)
pooled_risk(params_psi, n_r = 250, n_f = 180)  # use $rescaled as the recommended value
evaluate(params_psi, n_r = 250, n_f = 180)     # D_u is NA_real_ with D_u_note when psi != 1
```

## Quick start B: from a constrained lavaan fit (any number of items and response options)

The example uses five items with four options; any number of items works, provided every item has the same number of options and the model is identified.

The CSV supplied with the package is simulated, not empirical data. It has
5 items, 4 categories, and 5,000 people in each group. The attached
`generate_example.R` records its parameters and seed. Choose group order
explicitly so that the reference mean is fixed at zero.

```r
library(ordinvrisk)
if (requireNamespace("lavaan", quietly = TRUE)) {
  data <- read.csv(system.file("extdata", "example.csv", package = "ordinvrisk"))
  data$group <- factor(data$group, levels = c("reference", "focal"))
  model <- '
    eta =~ c(l1,l1)*y1 + c(l2,l2)*y2 + c(l3,l3)*y3 +
           c(l4,l4)*y4 + c(l5,l5)*y5
    eta ~~ c(1,1)*eta
    eta ~ c(0,NA)*1
    y1 ~ c(0,0)*1
    y2 ~ c(0,0)*1
    y3 ~ c(0,0)*1
    y4 ~ c(0,0)*1
    y5 ~ c(0,0)*1
    y1 ~~ c(1,NA)*y1
    y2 ~~ c(1,NA)*y2
    y3 ~~ c(1,NA)*y3
    y4 ~~ c(1,NA)*y4
    y5 ~~ c(1,NA)*y5
  '
  fit <- lavaan::cfa(model, data = data, group = "group",
                     group.label = c("reference", "focal"),
                     ordered = paste0("y", 1:5), estimator = "WLSMV",
                     parameterization = "theta", std.lv = TRUE,
                     group.equal = c("loadings", "thresholds"))
  extracted <- params_from_lavaan(fit, reference = "reference")
  print(extracted)
  print(risk_from_lavaan(fit, reference = "reference"))
}
```

Extraction checks the following in order: exactly two groups; a single factor;
all indicators ordered with the same number of categories; theta
parameterization; convergence; a proper solution; no residual covariances;
equal loadings and thresholds (within 1e-8); both latent variances one; both
groups' indicator intercepts zero; reference latent mean zero. It reports the
first failed condition in English and does not silently rescale a model.
The focal latent mean is returned as `alpha`; risk still uses zero.
`risk_from_lavaan` uses the two group sizes reported by lavaan.

## When to avoid interpreting these calculations as validation

The sealed calculation grid covered C in {2,3,5,7}, J in {5,10,20}, constant
loadings .6 or arithmetic .4–.8, reference residual variance .64 or 1, selected
variance ratios .25–4, threshold shifts 0, .5, 1, -1, reference n in
{30,100,300,1000}, and group-size ratios .5 or 1. The Python built-in fitter separately
covered 5 items and 6 categories. Arbitrary arrays are supported for calculation
but are not thereby validated. Small unequal groups merit the corrected
approximation and a design-specific MC check.

`K` is a calibration approximation; `D_tol` solves K(D)=e and is not an
independently MC-validated boundary at every value. `D_u` has no such calibration
interpretation. Misspecified links, latent distributions, residual dependence,
or unequal loadings/thresholds fall outside the model. The calculations neither
diagnose nor correct misspecification. Plug-in estimates ignore parameter
uncertainty and numerical agreement alone does not validate a model.

The Python package also has a built-in fitter (fit_m1, five items with six options) and delta intervals.
Those intervals concern parameter-estimation uncertainty of an approximation,
excluding approximation error and model misspecification. Neither that fitter
nor those intervals nor the parametric bootstrap reported in the manuscript is included here.
lavaan WLSMV fitting is a different estimator from the Python built-in fitter (marginal maximum likelihood).

## Common errors

Use a matrix, not a vector, for a single item's thresholds. Supply positive
loadings and residual variances, finite values, and strictly increasing
thresholds within each row. Sample sizes must be integers at least two.
`tolerable_D` needs a target strictly between .05 and 1. JSON accepts only
numeric parameter objects and arrays, optionally wrapped in `params`, `n_r`,
and `n_f`; strings, logical values, null, and duplicate keys are rejected.
An unsupported lavaan fit must be reconsidered against the assumptions; the
interface does not transform it into an admissible model. A numerical
convergence error is a failed calculation and must be reported.

See `?ordinvrisk` for the function list and `doc/guide.md` in the installed
package for parameter conversion and planning examples.

## License

MIT (code); CC BY 4.0 (documentation); see LICENSE
