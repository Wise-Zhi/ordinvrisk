\name{validate_params}
\alias{validate_params}
\title{Check an Ordinal Parameter List}
\description{Are these arrays a valid input to the calculation? Checks dimensions, positive loadings and variances, finite values, and increasing thresholds.}
\usage{validate_params(params)}
\arguments{\item{params}{A list containing positive item loadings (lambda), a J by C-1 threshold matrix (tau), reference and focal residual variances (theta_r, theta_f), and focal latent mean (alpha). Reference variances default to one and alpha to zero. Optional link, distribution, psi, and C fields must agree with probit, normal, a finite positive focal latent variance (default 1), and threshold count.}}
\value{A validated list: lambda (loadings), tau (thresholds), theta_r and theta_f (residual variances), alpha (focal mean), psi (focal latent variance), and C (category count). Invalid inputs raise an English error.}
\examples{
p <- list(lambda = .7, tau = matrix(0, 1, 1), theta_f = 2)
validate_params(p)
}
