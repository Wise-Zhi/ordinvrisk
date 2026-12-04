\name{ordinvrisk}
\alias{ordinvrisk}
\alias{ordinvrisk-package}
\docType{package}
\title{Ordinal Total Score Noninvariance Risk}
\description{How often could a total-score Welch test reject under equal latent means when loadings, thresholds or residual variances differ between the groups? This package calculates model-based approximations and Monte Carlo checks.}
\details{Start with \code{validate_params} or \code{read_params_json}, then use \code{total_score_moments}, \code{evaluate}, and \code{pooled_risk}. \code{rejection_rate} selects one risk approximation. \code{dmacs_scale} returns signed and unsigned discrepancies. \code{calibration_K} and \code{tolerable_D} provide calibration and its inverse. \code{mc_check} checks a design by simulation. For an admissible constrained lavaan fit, use \code{params_from_lavaan} and \code{risk_from_lavaan}.

The model requires locally independent ordinal probit items, normal latent variables (reference variance one; optional positive focal variance \code{psi}, default one), reference loadings and thresholds with optional focal loadings (\code{lambda_f}) and thresholds (\code{tau_f}), and positive residual variances. Loadings must be positive. Thresholds must increase strictly within each item and may be negative. Risk uses equal latent means even when parameters contain nonzero alpha. Arbitrary supported arrays are not thereby validated. Plug-in risks ignore parameter uncertainty and model misspecification. The package does not fit models itself; 95\% delta intervals are available for lavaan fits through \code{risk_from_lavaan}. See the installed README and doc/guide.md.}
\examples{
library(ordinvrisk)
p <- list(lambda = .7, tau = matrix(0, 1, 1), theta_f = 2)
evaluate(p, 50, 60)
}
