\name{total_score_moments}
\alias{total_score_moments}
\title{Calculate the Distribution Moments of a Sum Score}
\description{What are the expected score, its variance, and its third central moment? Items are scored 1 through C. Focal moments use the supplied latent mean.}
\usage{total_score_moments(params, group)}
\arguments{
\item{params}{An ordinal parameter list; see \code{validate_params}. Optional \code{lambda_f} and \code{tau_f} override the reference values for the focal group. Optional \code{psi} sets the focal latent variance (default 1), scaling focal loadings by its square root.}
\item{group}{The reference group (\code{"r"}) or focal group (\code{"f"}).}}
\value{A list with mean (expected sum score), variance (second central moment), and k3 (third central moment). Reference alpha is zero; focal alpha is supplied.}
\details{Gauss-Hermite nodes use Golub-Welsch eigenvalues. Node counts double from 32 to 4096 until absolute moment differences are at most 1e-10; failure raises an error.}
\examples{
p <- list(lambda = .7, tau = matrix(0, 1, 1), theta_f = 2, alpha = .5)
total_score_moments(p, "r")
total_score_moments(p, "f")
}
