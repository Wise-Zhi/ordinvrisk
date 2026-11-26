\name{tolerable_D}
\alias{tolerable_D}
\title{Find a Calibration Boundary}
\description{How large can the magnitude of the signed discrepancy be at a specified calibration probability? Inverts \code{calibration_K}.}
\usage{tolerable_D(n_r, n_f, e)}
\arguments{
\item{n_r}{The planned reference sample size, an integer at least two.}
\item{n_f}{The planned focal sample size, an integer at least two.}
\item{e}{The target rejection probability, strictly between .05 and 1.}}
\value{The nonnegative signed-discrepancy magnitude (D) satisfying K(D)=e. It does not bound D_u and is not independently MC-validated at every point.}
\examples{tolerable_D(100, 50, .10)}
