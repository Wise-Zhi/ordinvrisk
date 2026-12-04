\name{dmacs_scale}
\alias{dmacs_scale}
\title{Measure Conditional Total Score Discrepancy}
\description{How different are the expected sum scores at the same latent level? Summarizes conditional focal minus reference score differences at equal latent means.}
\usage{dmacs_scale(params)}
\arguments{\item{params}{An ordinal parameter list; alpha is ignored.}}
\value{A list containing D_s (signed average difference) and D_u (root mean squared difference), each divided by the pooled total-score standard deviation. D_u is \code{NA_real_} with a D_u_note if either loading or threshold array differs across groups or psi differs from one.}
\examples{
p <- list(lambda = .7, tau = matrix(.5, 1, 1), theta_f = 2)
dmacs_scale(p)
}
