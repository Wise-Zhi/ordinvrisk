\name{lavaan_syntax}
\alias{lavaan_syntax}
\title{Generate Constrained Two-Group Ordinal Model Syntax}
\description{Generates the model string for a single-factor two-group model with equal loadings, unit latent variances, zero indicator intercepts, a zero reference latent mean, and unit reference residual variances.}
\usage{lavaan_syntax(items, factor = "eta")}
\arguments{
\item{items}{A nonempty character vector of unique ordered item names.}
\item{factor}{The latent factor name.}
}
\value{A character string for \code{lavaan::cfa}. Set \code{parameterization = "theta"} and \code{group.equal = c("loadings", "thresholds")} in the fitting call.}
\examples{cat(lavaan_syntax(paste0("y", 1:5)))}
