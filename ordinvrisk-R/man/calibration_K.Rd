\name{calibration_K}
\alias{calibration_K}
\title{Calibrate a Signed Discrepancy}
\description{What rejection probability corresponds to this standardized signed discrepancy under the calibration approximation?}
\usage{calibration_K(D_s, n_r, n_f)}
\arguments{
\item{D_s}{A finite signed standardized conditional score discrepancy.}
\item{n_r}{The reference sample size, an integer at least two.}
\item{n_f}{The focal sample size, an integer at least two.}}
\value{A calibration probability (K) using the two noncentral t tails, degrees of freedom n_r+n_f-2, and noncentrality D_s times the square root of n_r*n_f/(n_r+n_f). This is an approximation, not a separate MC validation.}
\examples{calibration_K(.1, 100, 50)}
