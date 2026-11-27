# Run from the package root to regenerate the example dataset. No lavaan dependency.
# Same generator as mc_check; this example has alpha=0.
generate_example <- function(path) {
  p <- list(lambda = rep(.7, 5), tau = matrix(rep(c(-1, 0, 1), each = 5), 5, 3),
            theta_r = rep(1, 5), theta_f = c(.5, .7, 1, 1.4, 2))
  set.seed(20261412, kind = 'Mersenne-Twister', normal.kind = 'Inversion', sample.kind = 'Rejection')
  draw <- function(theta) {
    eta <- rnorm(5000)
    vapply(1:5, function(j) {
      z <- .7 * eta + rnorm(5000) * sqrt(theta[j])
      as.integer(1 + (z > -1) + (z > 0) + (z > 1))
    }, integer(5000))
  }
  scores <- rbind(draw(p$theta_r), draw(p$theta_f))
  colnames(scores) <- paste0('y', 1:5)
  data <- data.frame(group = rep(c('reference', 'focal'), each = 5000), scores)
  write.csv(data, path, row.names = FALSE)
  invisible(data)
}
