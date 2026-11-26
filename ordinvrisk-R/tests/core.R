library(ordinvrisk)
p <- list(lambda = .7, tau = matrix(0, 1, 1), theta_r = 1, theta_f = 2, alpha = .5)
m <- total_score_moments(p, 'r')
stopifnot(abs(m$mean - 1.5) < 1e-12, abs(m$variance - .25) < 1e-12,
          abs(m$k3) < 1e-12)
cut <- pnorm(-.7 * .5 / sqrt(.7^2 + 2))
stopifnot(abs(total_score_moments(p, 'f')$mean - (2 - cut)) < 1e-10)
x <- evaluate(p, 50, 60)
p$alpha <- 0
stopifnot(identical(x, evaluate(p, 50, 60)), abs(x$K - .05) < 1e-10)
a <- mc_check(p, 40, 30, 5, 703, export_totals = TRUE)
b <- mc_check(p, 40, 30, 5, 703, export_totals = TRUE)
stopifnot(identical(a, b))
for (i in 1:5) stopifnot(abs(t.test(a$totals$r[i, ], a$totals$f[i, ])$p.value - a$p_values[i]) < 1e-12)
bad <- list(p, p, p, p, p, p)
bad[[1]]$lambda <- 0; bad[[2]]$tau <- matrix(c(0, 0), 1, 2)
bad[[3]]$theta_r <- 0; bad[[4]]$theta_f <- c(1, 2)
bad[[5]]$lambda <- NaN; bad[[6]]$tau <- matrix(numeric(), 1, 0)
for (v in bad) stopifnot(inherits(try(validate_params(v), silent = TRUE), 'try-error'))
if (requireNamespace('lavaan', quietly = TRUE)) {
  # This checks argument rejection only, not a fitted model.
  stopifnot(inherits(try(params_from_lavaan(list(), 'reference'), silent = TRUE), 'try-error'))
}
