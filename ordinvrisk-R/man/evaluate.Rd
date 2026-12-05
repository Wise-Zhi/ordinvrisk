\name{evaluate}
\alias{evaluate}
\title{Calculate Total-Score Test Risk}
\description{How often could a total-score Welch test reject under equal latent means? Calculates signed and unsigned discrepancies, two risk approximations, and calibration quantities.}
\usage{evaluate(params, n_r, n_f)}
\arguments{
\item{params}{An ordinal parameter list; see \code{validate_params}. Risk sets alpha to zero. Optional \code{psi} sets the focal latent variance (default 1).}
\item{n_r}{The reference sample size, an integer at least two.}
\item{n_f}{The focal sample size, an integer at least two.}}
\value{A list with D_s (signed score difference divided by pooled sum-score standard deviation), D_u (root mean squared conditional score difference on that scale), K (calibration probability from D_s), original (original Welch rejection approximation), corrected (skewness-corrected approximation), and D_tol (positive calibration boundary at probability .10). D_u is \code{NA_real_} with an accompanying D_u_note when loadings or thresholds differ across groups or psi differs from one. \code{diagnostics} gives clipping, minimum category probability, group variances and skewness, range status and warnings. It always includes \code{E_min}, the smallest expected category count across items, categories and groups. The stress-test diagnostic \code{failure_flag} is true when \code{E_min < 2} or the corrected approximation is clipped. \code{in_validated_range} independently checks each dimension of the validation grid. A focal latent variance other than 1 is outside that range.}
\details{Rejection is two-sided at significance .05. These are model-based approximations, not estimated latent mean tests. Plug-in parameter uncertainty and misspecification are excluded. K is an approximation; D_u does not share its calibration interpretation.}
\section{Baseline and preset warning bounds}{
\code{baseline} is the corrected risk with \code{theta_f = theta_r}, preserving both groups' loadings, thresholds and latent variances. \code{delta_risk} is \code{corrected - baseline}. To assess loading or threshold differences, specify a separate counterfactual. The preset warning bounds check each loading ratio against [0.7, 1.3] and each absolute threshold difference divided by \code{sqrt(lambda^2 + theta_r)} against a maximum of 0.4. A warning recommends verification with \code{mc_check()} when either bound is exceeded.
}
\examples{
p <- list(lambda = rep(.7, 3), tau = matrix(0, 3, 1),
          theta_f = c(.5, 1, 2))
evaluate(p, 100, 50)
}
