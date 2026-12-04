\name{mc_check}
\alias{mc_check}
\title{Simulate a Design-specific Risk Check}
\description{Does simulation of this ordinal design support the approximate rejection probability? Simulates two-group sum scores and applies the two-sided Welch test at .05.}
\usage{mc_check(params, n_r, n_f, R, seed, heartbeat = NULL, export_totals = FALSE)}
\arguments{
\item{params}{An ordinal parameter list; alpha is set to zero. Optional \code{lambda_f} and \code{tau_f} override the reference values when drawing the focal group. Optional \code{psi} sets the focal latent variance (default 1), scaling focal loadings by its square root.}
\item{n_r}{The reference sample size per repetition, an integer at least two.}
\item{n_f}{The focal sample size per repetition, an integer at least two.}
\item{R}{The positive integer number of repetitions.}
\item{seed}{An R integer seed from zero to the largest signed R integer. Sets the global RNG state to Mersenne-Twister with inversion normal draws.}
\item{heartbeat}{Optional function receiving completed and total repeat counts every 50 repeats and at completion.}
\item{export_totals}{Whether to include per-repeat sum scores and test results. Defaults to FALSE.}}
\value{A list with rejected (rejection count), R (repeat count), rate (fraction rejected), interval (lower and upper 99 percent Wilson limits), confidence (.99), and target (test description). When exported, totals contains matrices r and f with one repeat per row; p_values contains two-sided Welch p values; decisions contains rejection indicators.}
\details{Scores sum item categories 1 through C. RNG draws are reproducible in R but do not equal Python PCG64 draws. The interval quantifies simulation sampling error of the rejection fraction.}
\examples{
p <- list(lambda = rep(.7, 3), tau = matrix(0, 3, 1), theta_f = c(.5, 1, 2))
mc_check(p, 40, 30, R = 10, seed = 705)
}
