\name{params_from_standardized}
\alias{params_from_standardized}
\title{Convert Delta-Scale Ordinal Parameters to Theta Scale}
\description{Converts reference-group standardized loadings and thresholds using a reference latent variance of one.}
\usage{params_from_standardized(std_loading, thresholds, theta_ratio, psi = 1)}
\arguments{
\item{std_loading}{A vector of standardized loadings strictly between zero and one.}
\item{thresholds}{A matrix of standardized thresholds, with items in rows.}
\item{theta_ratio}{Focal-to-reference residual variance ratios by item.}
\item{psi}{The focal latent variance, preserved without conversion.}
}
\details{Each reference loading and its thresholds are divided by the square root of one minus the squared standardized loading. Reference residual variances are one.}
\value{A validated parameter list for \code{evaluate}.}
\examples{params_from_standardized(.6, matrix(c(-.5, .5), 1), 1.5)}
