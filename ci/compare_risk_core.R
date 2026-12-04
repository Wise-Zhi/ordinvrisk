args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
points <- read.csv(args[[1]], stringsAsFactors = FALSE)
library(ordinvrisk)
ns <- getNamespace("ordinvrisk")
dll <- dyn.load(normalizePath(args[[2]], winslash = "/", mustWork = TRUE))
stopifnot(.Call("C_ordinvrisk_init_gh",
               system.file("extdata", package = "ordinvrisk", mustWork = TRUE),
               PACKAGE = dll[["name"]]) == 0L)

compare <- function(point) {
  data <- points[points$point == point, , drop = FALSE]
  tau <- as.matrix(data[, startsWith(names(data), "threshold_"), drop = FALSE])
  p <- list(lambda = data$lambda, tau = tau, theta_r = data$theta_r,
            theta_f = data$theta_f, alpha = 0, psi = 1)
  nr <- as.double(data$nr[[1L]])
  nf <- as.double(data$nf[[1L]])
  ref <- ns$.lavaan_evaluate(p, nr, nf)$corrected
  cpp <- .Call("C_ordinvrisk_eval_corrected", p$lambda, p$tau, p$theta_r,
               p$lambda, p$tau, p$theta_f, p$psi, nr, nf, PACKAGE = dll[["name"]])
  data.frame(point = point, reference = sprintf("%.17g", ref),
             compiled = sprintf("%.17g", cpp[[2L]]), status = as.integer(cpp[[1L]]))
}

write.csv(do.call(rbind, lapply(unique(points$point), compare)), args[[3]], row.names = FALSE)
