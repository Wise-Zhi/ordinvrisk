# Parameter conversion and planning

R CMD check passes with and without lavaan on Windows, macOS and Linux (GitHub Actions runners, R 4.6.2).

Read the README first. These calculations describe total-score testing under
equal latent means and unequal residual variances. They assume invariant
loadings and thresholds, local independence, a probit link, normal latent
variables, and unit latent variances.

## What is extracted from lavaan?

The interface returns unstandardized loadings (`lambda`), thresholds (`tau`),
reference and focal residual variances (`theta_r`, `theta_f`), focal latent mean
(`alpha`), and category count (`C`). The reference mean must be zero. Threshold
rows follow lavaan's indicator order; threshold columns follow t1, t2, and so
on. No change of latent or residual units is performed. Use the complete model
and data example in the README; a fit must satisfy every admission condition
there before extraction is meaningful.

With unit latent variance, the unscaled response covariance is
lambda lambda' + diag(theta). Its diagonal gives response variances. Thresholds
relative to the latent mean are tau - lambda alpha. lavaan's ordered implied
covariance and thresholds are scaled: divide each response by its standard
deviation before comparing them. In particular, the implied covariance diagonal
is one. Do not compare raw theta-parameterization thresholds to scaled implied
thresholds. Category probabilities use the normal CDF at adjacent scaled
thresholds, with endpoints minus and plus infinity.

`params_from_lavaan` preserves the fitted focal latent mean. In contrast,
`risk_from_lavaan` evaluates residual-variance risk at alpha=0, with group sizes
from the fitted model. These are different questions. WLSMV estimates and the
Python package's full-information estimates from the built-in fitter need not agree.

## Plan a calibration boundary

This asks how large the magnitude of the signed standardized score discrepancy
can be at a chosen calibration probability, for planned group sizes.

```r
library(ordinvrisk)
planning <- data.frame(n_r = c(50, 100, 300), n_f = c(50, 50, 150))
planning$D_at_10_percent <- mapply(tolerable_D, planning$n_r, planning$n_f,
                                   MoreArgs = list(e = .10))
print(planning)
stopifnot(all(planning$D_at_10_percent > 0))
```

The boundary decreases as information increases; a smaller discrepancy may
then produce the same rejection probability. This is a calibration calculation,
not an independent MC guarantee or a general sample-size recommendation.
It does not bound the unsigned discrepancy D_u. Select the target before
examining observed risks; estimation uncertainty remains separate.

## Correspondence with Python and the web tool

The R list uses the same fields as a Python dictionary and the web parameter
JSON. Both `evaluate` functions return D_s, D_u, K, original, corrected, and
D_tol. `rejection_rate` selects original or corrected. `dmacs_scale` returns the
two discrepancies. `calibration_K` maps a signed discrepancy to calibration
probability and `tolerable_D` inverts it for a positive boundary.
`total_score_moments` returns mean, variance and third central moment for
reference (`r`) or focal (`f`) sums scored from 1 to C.

```r
# This is a portable copy of the web tool's numeric JSON schema.
library(ordinvrisk)
text <- '{"params":{"lambda":[0.7],"tau":[[0]],"theta_r":[1],"theta_f":[2],"alpha":0},"n_r":50,"n_f":60}'
file <- tempfile(fileext = ".json")
writeLines(text, file)
input <- read_params_json(file)
print(evaluate(input$params, input$n_r, input$n_f))
```

`read_params_json` returns a validated parameter list for a bare parameter
object. A wrapped object returns `params`, `n_r`, and `n_f` and requires both
sample sizes. `validate_params` supplies default reference residual variances of one
and default alpha zero and returns the validated numeric list. Numerical
integration uses the same algorithms as the Python package; agreement with the
Python package was checked by comparing numerical results on test conditions,
not assumed from matching function names. R's MC uses R random numbers rather
than Python's PCG64 streams. With `export_totals=TRUE`, MC also returns
matrices `totals$r` and `totals$f` (one repetition per row), p values, and
rejection decisions for independent verification. An optional `heartbeat`
function receives completed and total repeat counts.

The web tool and Python also offer estimation with the built-in fitter and delta intervals; R only
extracts a constrained lavaan fit. No delta, bootstrap, or custom fitting
procedure is provided. Approximation error, model misspecification, unvalidated
designs, and plug-in uncertainty have the same limitations as in the README.
