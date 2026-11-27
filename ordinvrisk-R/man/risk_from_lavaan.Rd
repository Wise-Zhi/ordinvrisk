\name{risk_from_lavaan}
\alias{risk_from_lavaan}
\title{Calculate Residual Variance Risk from a lavaan Fit}
\description{What risk follows from a constrained fitted ordinal model? Extracts admissible parameters and calls \code{evaluate} with the fitted group sizes and alpha zero.}
\usage{risk_from_lavaan(fit, reference)}
\arguments{
\item{fit}{A fitted model meeting every \code{params_from_lavaan} admission condition.}
\item{reference}{The reference group's label or index (1 or 2).}}
\value{The \code{evaluate} list: D_s (signed discrepancy), D_u (unsigned discrepancy), K (calibration probability), original and corrected (Welch rejection approximations), and D_tol (calibration boundary at probability .10). Risks use equal latent means regardless of fitted alpha.}
\details{The optional lavaan package is required. Group sizes come from lavaan's nobs. These plug-in approximations ignore estimation uncertainty and misspecification. WLSMV fitting differs from the Python built-in fitter (marginal maximum likelihood).}
\examples{
if (requireNamespace("lavaan", quietly = TRUE)) {
  data <- read.csv(system.file("extdata", "example.csv", package = "ordinvrisk"))
  data$group <- factor(data$group, levels = c("reference", "focal"))
  model <- '
    eta =~ c(l1,l1)*y1 + c(l2,l2)*y2 + c(l3,l3)*y3 +
           c(l4,l4)*y4 + c(l5,l5)*y5
    eta ~~ c(1,1)*eta
    eta ~ c(0,NA)*1
    y1 ~ c(0,0)*1
    y2 ~ c(0,0)*1
    y3 ~ c(0,0)*1
    y4 ~ c(0,0)*1
    y5 ~ c(0,0)*1
    y1 ~~ c(1,NA)*y1
    y2 ~~ c(1,NA)*y2
    y3 ~~ c(1,NA)*y3
    y4 ~~ c(1,NA)*y4
    y5 ~~ c(1,NA)*y5
  '
  fit <- lavaan::cfa(model, data = data, group = "group",
                     group.label = c("reference", "focal"),
                     ordered = paste0("y", 1:5), estimator = "WLSMV",
                     parameterization = "theta", std.lv = TRUE,
                     group.equal = c("loadings", "thresholds"))
  params_from_lavaan(fit, "reference")
  risk_from_lavaan(fit, "reference")
}
}
