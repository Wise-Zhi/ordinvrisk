\name{pooled_risk}
\alias{pooled_risk}
\title{Calculate Pooled-Variance t-Test Rejection Risk}
\description{Approximates the two-sided .05 rejection probability of a pooled-variance two-sample t test on ordinal sum scores.}
\usage{pooled_risk(params, n_r, n_f)}
\arguments{
\item{params}{An ordinal parameter list; see \code{validate_params}. Optional \code{lambda_f} and \code{tau_f} override the reference values for the focal group. Optional \code{psi} sets the focal latent variance (default 1), scaling focal loadings by its square root.}
\item{n_r}{The reference sample size, an integer at least two.}
\item{n_f}{The focal sample size, an integer at least two.}}
\value{A list with \code{original} (equal-variance noncentral-t approximation), \code{rescaled} (variance-rescaled Satterthwaite normal approximation; recommended), \code{edgeworth} (rescaled approximation plus Q_1 and Q_2 Edgeworth terms; for reference only), \code{h} (ratio of the pooled-variance standard error to the actual standard error of the mean difference), and \code{df_effective} (Satterthwaite effective degrees of freedom).}
\details{The \code{rescaled} value is the recommended approximation for the pooled-variance t test. The \code{edgeworth} value adds first- and second-order non-normal cumulant terms and is provided for reference. If it fails, \code{edgeworth} is NaN and \code{edgeworth_note} gives the reason. The risk calculation uses alpha equal to zero.}
\section{Diagnostics}{
\code{diagnostics} includes \code{E_min}, the smallest expected category count across items, categories and groups. The stress-test diagnostic \code{failure_flag} is true when \code{E_min < 2} or the Edgeworth approximation is clipped. \code{in_validated_range} independently checks each dimension of the validation grid. See \code{\link{evaluate}} for the range checks and warning bounds.
}
\examples{
p <- list(lambda = rep(.7, 3), tau = matrix(0, 3, 1),
          theta_f = c(.5, 1, 2))
pooled_risk(p, 100, 50)
}
