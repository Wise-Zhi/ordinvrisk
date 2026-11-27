# Ports of frozen rate.py, calibration.py, science.dmacs, core.group_moments,
# core.rates_from_moments, corrected.tails, and public api.py adapters.
.sample_size <- function(n, name) {
  if (!is.numeric(n) || length(n) != 1 || !is.null(dim(n)) ||
      !is.finite(n) || n < 2 || n != floor(n))
    stop(paste(name, "must be a finite integer of at least two."))
  as.double(n)
}

.tail_rate <- function(c, df, nc) {
  v <- suppressWarnings(pt(c, df, nc, lower.tail = FALSE))
  if (!is.finite(v) || v < 0 || v > 1) {
    bounds <- qchisq(c(1e-15, 1 - 1e-15), df)
    v <- integrate(function(x) pnorm(nc - c * sqrt(x / df)) * dchisq(x, df),
                   bounds[1], bounds[2], abs.tol = 1e-13,
                   rel.tol = 1e-10, subdivisions = 500L)$value
  }
  v
}

calibration_K <- function(D_s, n_r, n_f) {
  nr <- .sample_size(n_r, "n_r"); nf <- .sample_size(n_f, "n_f")
  if (!is.numeric(D_s) || length(D_s) != 1 || !is.null(dim(D_s)) || !is.finite(D_s))
    stop("D_s must be a finite scalar.")
  df <- nr + nf - 2
  critical <- qt(.975, df)
  nc <- D_s * sqrt(nr * nf / (nr + nf))
  .tail_rate(critical, df, nc) + .tail_rate(critical, df, -nc)
}

tolerable_D <- function(n_r, n_f, e) {
  nr <- .sample_size(n_r, "n_r"); nf <- .sample_size(n_f, "n_f")
  if (!is.numeric(e) || length(e) != 1 || !is.null(dim(e)) ||
      !is.finite(e) || e <= .05 || e >= 1)
    stop("e must be a finite scalar in (0.05, 1).")
  uniroot(function(d) calibration_K(d, nr, nf) - e, c(0, 20), tol = 1e-12)$root
}

.conditional_mean <- function(p, theta, eta) {
  vapply(seq_along(p$lambda), function(j)
    rowSums(pnorm(outer(eta * p$lambda[j], p$tau[j, ], "-") / sqrt(theta[j]))),
    numeric(length(eta)))
}

# Keep the baseline pair-integral convergence criterion separate from k3.
.baseline_moments <- function(p, theta) {
  above <- pnorm(-p$tau / sqrt(p$lambda^2 + theta))
  mu <- rowSums(above)
  variances <- as.vector(above %*% (2 * seq_len(ncol(p$tau)) - 1)) - mu^2
  previous <- NULL
  for (nodes in c(32L, 64L, 128L, 256L, 512L, 1024L, 2048L, 4096L)) {
    q <- .quadrature(nodes)
    cm <- .conditional_mean(p, theta, q$x)
    cross <- crossprod(cm, q$w * cm)
    covariance <- cross - outer(mu, mu)
    variance <- sum(variances) + sum(covariance) - sum(diag(covariance))
    current <- c(cross, variance)
    if (!is.null(previous) && max(abs(current - previous)) <= 1e-10)
      return(list(mean = sum(mu), variance = variance))
    previous <- current
  }
  stop("Gauss-Hermite doubling did not reach absolute tolerance 1e-10.")
}

.dmacs <- function(p, r, f) {
  sd <- sqrt((r$variance + f$variance) / 2)
  previous <- NULL; old_standardized <- NULL
  for (nodes in c(32L, 64L, 128L, 256L, 512L, 1024L, 2048L, 4096L)) {
    q <- .quadrature(nodes)
    delta <- rowSums(.conditional_mean(p, p$theta_f, q$x) -
                     .conditional_mean(p, p$theta_r, q$x))
    current <- c(crossprod(q$w, delta), crossprod(q$w, delta * delta))
    standardized <- c(current[1] / sd, sqrt(max(0, current[2])) / sd)
    if (!is.null(previous) &&
        max(abs(c(current - previous, standardized - old_standardized))) <= 1e-10)
      return(list(D_s = standardized[1], D_u = standardized[2]))
    previous <- current; old_standardized <- standardized
  }
  stop("dMACS doubling failed absolute tolerance 1e-10.")
}

# The risk calculation doubles on the mean residual, variance and k3.
# The public total-score moments double on the restored mean instead.
.risk_cumulants_at_nodes <- function(p, theta, q) {
  conditional <- .conditional_raw(p$lambda, p$tau, theta, 0, q$x)
  raw <- vapply(seq_len(3), function(k)
    .fsum(q$w * conditional$raw[, k]), numeric(1))
  m1 <- raw[1]; m2 <- raw[2]; m3 <- raw[3]
  c(m1, m2 - m1^2, m3 - 3 * m2 * m1 + 2 * m1^3)
}

.risk_k3 <- function(p, theta) {
  previous <- NULL
  for (nodes in c(32L, 64L, 128L, 256L, 512L, 1024L, 2048L, 4096L)) {
    current <- .risk_cumulants_at_nodes(p, theta, .quadrature(nodes))
    if (!is.null(previous) && max(abs(current - previous)) <= 1e-10)
      return(current[3])
    previous <- current
  }
  stop("cumulant doubling did not reach absolute 1e-10.")
}

.D_U_NOTE <- "D_u is not uniquely defined when focal latent variance psi != 1."

dmacs_scale <- function(params) {
  p <- validate_params(params)
  if (p$psi == 1)
    return(.dmacs(p, .baseline_moments(p, p$theta_r), .baseline_moments(p, p$theta_f)))
  p_f <- p
  p_f$lambda <- p$lambda * sqrt(p$psi)
  r <- .baseline_moments(p, p$theta_r)
  f <- .baseline_moments(p_f, p$theta_f)
  list(D_s = (f$mean - r$mean) / sqrt((r$variance + f$variance) / 2),
       D_u = NA_real_, D_u_note = .D_U_NOTE)
}

evaluate <- function(params, n_r, n_f) {
  p <- validate_params(params)
  nr <- .sample_size(n_r, "n_r"); nf <- .sample_size(n_f, "n_f")
  p$alpha <- 0
  if (p$psi == 1) {
    r <- .baseline_moments(p, p$theta_r)
    f <- .baseline_moments(p, p$theta_f)
    d <- .dmacs(p, r, f)
    p_f <- p
  } else {
    p_f <- p
    p_f$lambda <- p$lambda * sqrt(p$psi)
    r <- .baseline_moments(p, p$theta_r)
    f <- .baseline_moments(p_f, p$theta_f)
    d <- list(D_s = (f$mean - r$mean) / sqrt((r$variance + f$variance) / 2),
              D_u = NA_real_)
  }
  se2 <- r$variance / nr + f$variance / nf
  if (se2 == 0) {
    original <- corrected <- as.numeric(f$mean != r$mean)
  } else {
    df <- se2^2 / ((r$variance / nr)^2 / (nr - 1) + (f$variance / nf)^2 / (nf - 1))
    nc <- (f$mean - r$mean) / sqrt(se2)
    critical <- qt(.975, df)
    upper <- .tail_rate(critical, df, nc)
    lower <- .tail_rate(critical, df, -nc)
    original <- upper + lower
    kr <- .risk_k3(p, p$theta_r)
    kf <- .risk_k3(p_f, p$theta_f)
    a <- (kf / nf^2 - kr / nr^2) / se2^1.5
    correction <- function(x) {
      z <- x - nc
      a * (1 - z^2 + 3 * x * z) * dnorm(z) / 6
    }
    upper <- min(1, max(0, upper - correction(critical)))
    lower <- min(1, max(0, lower + correction(-critical)))
    corrected <- min(1, upper + lower)
    if (any(!is.finite(c(corrected, upper, lower, a))))
      stop("Nonfinite corrected probability.")
  }
  if (p$psi == 1) {
    return(list(D_s = d$D_s, D_u = d$D_u, K = calibration_K(d$D_s, nr, nf),
                original = original, corrected = corrected, D_tol = tolerable_D(nr, nf, .10)))
  }
  list(D_s = d$D_s, D_u = NA_real_, D_u_note = .D_U_NOTE,
       K = calibration_K(d$D_s, nr, nf),
       original = original, corrected = corrected, D_tol = tolerable_D(nr, nf, .10))
}

rejection_rate <- function(params, n_r, n_f, method = "corrected") {
  if (length(method) != 1 || !method %in% c("original", "corrected"))
    stop("method must be 'original' or 'corrected'.")
  evaluate(params, n_r, n_f)[[method]]
}
