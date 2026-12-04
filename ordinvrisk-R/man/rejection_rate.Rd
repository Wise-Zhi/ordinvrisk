\name{rejection_rate}
\alias{rejection_rate}
\title{Select a Welch Rejection Approximation}
\description{What is the original or corrected rejection approximation under equal latent means? Selects one output of \code{evaluate}.}
\usage{rejection_rate(params, n_r, n_f, method = "corrected")}
\arguments{
\item{params}{An ordinal parameter list as in \code{evaluate}, including optional \code{lambda_f}, \code{tau_f}, and \code{psi}. Alpha is set to zero.}
\item{n_r}{The reference sample size, an integer at least two.}
\item{n_f}{The focal sample size, an integer at least two.}
\item{method}{The approximation to select: \code{"original"} or \code{"corrected"}.}}
\value{A numeric probability for a two-sided Welch test at .05. The corrected approximation includes the third-moment correction.}
\examples{
p <- list(lambda = .7, tau = matrix(0, 1, 1), theta_f = 2)
rejection_rate(p, 50, 60, "original")
}
