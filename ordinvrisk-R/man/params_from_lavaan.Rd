\name{params_from_lavaan}
\alias{params_from_lavaan}
\title{Extract Parameters from an Admissible lavaan Fit}
\description{Does this fitted ordinal model satisfy the calculation's assumptions, and what are its parameters? Checks admission conditions in order and returns unscaled parameters without silently changing units.}
\usage{params_from_lavaan(fit, reference)}
\arguments{
\item{fit}{A fitted two-group single-factor ordinal lavaan model using theta parameterization.}
\item{reference}{The reference group's label or index (1 or 2); its latent mean must be zero.}}
\value{A parameter list with lambda (positive loadings), tau (ordered thresholds in item rows), theta_r and theta_f (residual variances), alpha (focal latent mean), and C (category count).}
\details{Requires exactly two groups, a single factor, all indicators ordered with equal category counts, theta parameterization, convergence, a proper solution, no residual covariances, equal loadings and thresholds (tolerance 1e-8), both latent variances one, indicator intercepts zero, and reference latent mean zero. The first failed condition raises an English error. Focal alpha may be nonzero. For a full model syntax example see \code{risk_from_lavaan}. The optional lavaan package is required.}
\examples{
if (requireNamespace("lavaan", quietly = TRUE)) {
  # The full fitted model example is in ?risk_from_lavaan.
  stopifnot(inherits(try(params_from_lavaan(list(), "reference"), silent = TRUE),
                    "try-error"))
}
}
