.draw_totals <- function(p, n, focal) {
  # All MC risk checks use alpha=0, including when params supplies a mean.
  eta <- rnorm(n)
  theta <- if (focal) p$theta_f else p$theta_r
  if (focal) p <- .focal_parameters(p)
  lam <- p$lambda
  totals <- rep(length(p$lambda), n)
  for (j in seq_along(p$lambda)) {
    latent <- eta * lam[j] + rnorm(n) * sqrt(theta[j])
    for (threshold in p$tau[j, ]) totals <- totals + (latent > threshold)
  }
  totals
}

.welch <- function(r, f) {
  nr <- length(r); nf <- length(f)
  delta <- mean(f) - mean(r)
  vr <- var(r); vf <- var(f); se2 <- vr / nr + vf / nf
  if (se2 == 0)
    return(list(p = if (delta == 0) NaN else 0, reject = delta != 0,
                zero_equal = (delta == 0), zero_unequal = (delta != 0)))
  df <- se2^2 / ((vr / nr)^2 / (nr - 1) + (vf / nf)^2 / (nf - 1))
  statistic <- abs(delta) / sqrt(se2)
  list(p = 2 * pt(statistic, df, lower.tail = FALSE), reject = statistic > qt(.975, df),
       zero_equal = FALSE, zero_unequal = FALSE)
}

.wilson <- function(k, n) {
  z <- qnorm(.995); p <- k / n
  center <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  radius <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(center - radius, center + radius)
}

mc_check <- function(params, n_r, n_f, R, seed, heartbeat = NULL, export_totals = FALSE) {
  p <- validate_params(params)
  nr <- .sample_size(n_r, "n_r"); nf <- .sample_size(n_f, "n_f")
  if (!is.numeric(R) || length(R) != 1 || !is.finite(R) || R < 1 || R != floor(R))
    stop("R must be a positive integer.")
  if (!is.numeric(seed) || length(seed) != 1 || !is.finite(seed) || seed != floor(seed) ||
      seed < 0 || seed > .Machine$integer.max) stop("seed must be a nonnegative R integer.")
  if (!is.logical(export_totals) || length(export_totals) != 1 || is.na(export_totals))
    stop("export_totals must be TRUE or FALSE.")
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  decisions <- logical(R); p_values <- numeric(R)
  zero_equal <- 0L; zero_unequal <- 0L
  if (export_totals) {
    reference <- matrix(0, R, nr); focal <- matrix(0, R, nf)
  }
  for (i in seq_len(R)) {
    r <- .draw_totals(p, nr, FALSE); f <- .draw_totals(p, nf, TRUE)
    test <- .welch(r, f); decisions[i] <- test$reject; p_values[i] <- test$p
    if (test$zero_equal) zero_equal <- zero_equal + 1L
    if (test$zero_unequal) zero_unequal <- zero_unequal + 1L
    if (export_totals) { reference[i, ] <- r; focal[i, ] <- f }
    if (!is.null(heartbeat) && (i %% 50 == 0 || i == R)) heartbeat(i, R)
  }
  rejected <- sum(decisions)
  result <- list(rejected = rejected, R = as.integer(R), rate = rejected / R,
                 interval = .wilson(rejected, R), confidence = .99,
                 zero_equal = zero_equal, zero_unequal = zero_unequal,
                 target = "alpha=0; two-sided Welch; significance=.05")
  if (export_totals) {
    result$totals <- list(r = reference, f = focal)
    result$p_values <- p_values; result$decisions <- decisions
  }
  result
}
