\name{evaluate}
\alias{evaluate}
\title{Calculate Residual Variance Risk}
\description{How often could a total-score Welch test reject under equal latent means? Calculates signed and unsigned discrepancies, two risk approximations, and calibration quantities.}
\usage{evaluate(params, n_r, n_f)}
\arguments{
\item{params}{An ordinal parameter list; see \code{validate_params}. Risk sets alpha to zero. Optional \code{psi} sets the focal latent variance (default 1).}
\item{n_r}{The reference sample size, an integer at least two.}
\item{n_f}{The focal sample size, an integer at least two.}}
\value{A list with D_s (signed average conditional score difference divided by pooled sum-score standard deviation), D_u (root mean squared conditional score difference on that scale, or NA_real_ when psi != 1, with an accompanying D_u_note element), K (calibration probability from D_s), original (baseline Welch rejection approximation), corrected (skewness-corrected approximation), and D_tol (positive calibration boundary at probability .10).}
\details{Rejection is two-sided at significance .05. These are model-based approximations, not estimated latent mean tests. Plug-in parameter uncertainty and misspecification are excluded. K is an approximation; D_u does not share its calibration interpretation.}
\examples{
p <- list(lambda = rep(.7, 3), tau = matrix(0, 3, 1),
          theta_f = c(.5, 1, 2))
evaluate(p, 100, 50)
}
