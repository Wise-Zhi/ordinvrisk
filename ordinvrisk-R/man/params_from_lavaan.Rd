\name{params_from_lavaan}
\alias{params_from_lavaan}
\title{Extract Parameters from an Admissible lavaan Fit}
\description{Does this fitted ordinal model satisfy the calculation's assumptions, and what are its parameters? Checks admission conditions in order and returns unscaled parameters without silently changing units.}
\usage{params_from_lavaan(fit, reference)}
\arguments{
\item{fit}{A fitted two-group single-factor ordinal lavaan model using theta parameterization.}
\item{reference}{The reference group's label or index (1 or 2); its latent mean must be zero.}}
\value{A parameter list with reference loadings and thresholds, residual variances by group, alpha (focal latent mean), psi (focal latent variance), and C (category count). Differing focal loadings and thresholds are returned as lambda_f and tau_f.}
\details{Requires two groups, one factor, ordered indicators with equal category counts, theta parameterization, convergence, a proper solution (\code{post.check} is true), a finite \code{vcov} matrix, positive variances, no residual covariances, zero indicator intercepts and reference latent mean, and unit reference latent variance. The focal mean may be freely estimated. Risk sets alpha to zero and leaves thresholds on their fitted scale. A freely estimated focal latent variance requires at least one loading constrained equal across groups in the parameter table. Its anchor item must have fixed zero intercepts and either a shared threshold with equal positive fixed residual variances or two distinct shared thresholds. The reference latent mean and variance must be fixed to zero and one. See \code{risk_from_lavaan} for a model syntax example. The optional lavaan package is required.}
\examples{
if (requireNamespace("lavaan", quietly = TRUE)) {
  # The full fitted model example is in ?risk_from_lavaan.
  stopifnot(inherits(try(params_from_lavaan(list(), "reference"), silent = TRUE),
                    "try-error"))
}
}
