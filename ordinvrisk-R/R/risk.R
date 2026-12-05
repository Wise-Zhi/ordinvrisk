# Score moments, score differences, calibration, and rejection probabilities.

.VAR_MIN <- 1e-12
.VAR_ERR <- "The sum-score variance is zero or not finite; risk is undefined."
.RANGE_WARNING <- paste0(
  "Analytic approximation may be inaccurate (tail probability clipped or ",
  "input outside the validated range)"
)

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
      !is.finite(e) || e < .05 || e >= 1)
    stop("e must be in [0.05, 1)")
  if (e == .05) return(0.0)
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

.check_variances <- function(vr, vf) {
  if (!is.finite(vr) || !is.finite(vf) || vr <= .VAR_MIN || vf <= .VAR_MIN)
    stop(.VAR_ERR)
}

.group_min_prob <- function(lam, tau, theta) {
  sd <- sqrt(lam^2 + theta)
  above <- pnorm(-tau / sd)
  cum <- cbind(0, 1 - above, 1)
  probs <- cum[, -1, drop = FALSE] - cum[, -ncol(cum), drop = FALSE]
  min(probs)
}

.min_category_prob <- function(lam, tau, tr, tf, psi = 1) {
  lam_f <- if (psi == 1) lam else lam * sqrt(psi)
  min(.group_min_prob(lam, tau, tr), .group_min_prob(lam_f, tau, tf))
}

.build_diagnostics <- function(lam, tau, tr, tf, psi, nr, nf, vr, vf, kr, kf, clipped,
                               focal = NULL) {
  bounds <- .validated_range()
  tol <- bounds$tolerance
  J <- length(lam)
  C <- ncol(tau) + 1L
  ratio <- nf / nr
  std_l <- lam / sqrt(lam^2 + tr)
  th_ratio <- tf / tr
  raw_lam_f <- if (is.null(focal)) lam else focal$lambda
  tau_f <- if (is.null(focal)) tau else focal$tau
  lam_f <- if (psi == 1) raw_lam_f else raw_lam_f * sqrt(psi)
  prob_r <- .group_min_prob(lam, tau, tr)
  prob_f <- .group_min_prob(lam_f, tau_f, tf)
  min_prob <- min(prob_r, prob_f)
  e_min <- min(nr * prob_r, nf * prob_f)

  out_of_range <- character(0)
  if (J < bounds$J[1]) {
    out_of_range <- c(out_of_range, sprintf("J=%d < %d", J, as.integer(bounds$J[1])))
  } else if (J > bounds$J[2]) {
    out_of_range <- c(out_of_range, sprintf("J=%d > %d", J, as.integer(bounds$J[2])))
  }
  if (C < bounds$C[1]) {
    out_of_range <- c(out_of_range, sprintf("C=%d < %d", C, as.integer(bounds$C[1])))
  } else if (C > bounds$C[2]) {
    out_of_range <- c(out_of_range, sprintf("C=%d > %d", C, as.integer(bounds$C[2])))
  }
  if (nr < bounds$n_r[1]) {
    out_of_range <- c(out_of_range, sprintf("n_r=%d < %d", as.integer(nr), as.integer(bounds$n_r[1])))
  } else if (nr > bounds$n_r[2]) {
    out_of_range <- c(out_of_range, sprintf("n_r=%d > %d", as.integer(nr), as.integer(bounds$n_r[2])))
  }
  if (ratio < bounds$sample_size_ratio[1] - tol) {
    out_of_range <- c(out_of_range, sprintf("sample_size_ratio=%.6g < %.6g", ratio, bounds$sample_size_ratio[1]))
  } else if (ratio > bounds$sample_size_ratio[2] + tol) {
    out_of_range <- c(out_of_range, sprintf("n_f/n_r=%.6g > %.6g: focal group larger than reference group", ratio, bounds$sample_size_ratio[2]))
  }
  if (min(std_l) < bounds$std_loading[1] - tol) {
    out_of_range <- c(out_of_range, sprintf("min(std_loading)=%.6g < %.6g", min(std_l), bounds$std_loading[1]))
  }
  if (max(std_l) > bounds$std_loading[2] + tol) {
    out_of_range <- c(out_of_range, sprintf("max(std_loading)=%.6g > %.6g", max(std_l), bounds$std_loading[2]))
  }
  if (min(th_ratio) < bounds$theta_ratio[1] - tol) {
    out_of_range <- c(out_of_range, sprintf("min(theta_ratio)=%.6g < %.6g", min(th_ratio), bounds$theta_ratio[1]))
  }
  if (max(th_ratio) > bounds$theta_ratio[2] + tol) {
    out_of_range <- c(out_of_range, sprintf("max(theta_ratio)=%.6g > %.6g", max(th_ratio), bounds$theta_ratio[2]))
  }
  if (min_prob < bounds$min_category_prob_min - tol) {
    out_of_range <- c(out_of_range, sprintf("min_category_prob=%.6g < %.6g", min_prob, bounds$min_category_prob_min))
  }

  preset_reasons <- character(0)
  if (!is.null(focal)) {
    preset <- bounds$preset_group_specific
    ratio_f <- focal$lambda / lam
    lo <- preset$loading_ratio[1]
    hi <- preset$loading_ratio[2]
    if (any(ratio_f < lo | ratio_f > hi))
      preset_reasons <- c(preset_reasons, sprintf("lambda_f / lambda outside [%g, %g]", lo, hi))
    shift_f <- abs(focal$tau - tau) / sqrt(lam^2 + tr)
    maximum <- preset$standardized_threshold_difference_max
    if (any(shift_f > maximum))
      preset_reasons <- c(preset_reasons, sprintf("standardized tau_f difference exceeds %g", maximum))
    out_of_range <- c(out_of_range, preset_reasons)
  }
  if (psi != 1)
    out_of_range <- c(out_of_range,
                      "psi != 1 (focal latent variance checked only in the empirical example)")
  in_range <- length(out_of_range) == 0L
  failure_flag <- isTRUE(clipped) || e_min < 2
  reasons <- character(0)
  if (e_min < 2)
    reasons <- c(reasons, "smallest expected category count is below 2")
  if (isTRUE(clipped))
    reasons <- c(reasons, "corrected approximation clipped")
  if (!in_range && (!length(preset_reasons) || failure_flag || psi != 1))
    reasons <- c(reasons, .RANGE_WARNING)
  if (length(preset_reasons))
    reasons <- c(reasons, paste0("Preset warning bounds for group-specific parameters exceeded (",
                                paste(preset_reasons, collapse = "; "), ")"))
  diagnostics <- list(
    min_category_prob = as.double(min_prob),
    var_r = as.double(vr),
    var_f = as.double(vf),
    in_validated_range = in_range,
    out_of_range = out_of_range,
    warning = if (length(reasons)) paste(c(reasons, "verify with mc_check()."), collapse = "; ") else NULL,
    E_min = e_min,
    failure_flag = failure_flag
  )
  if (!is.null(kr) && !is.null(kf)) {
    diagnostics$skew_r <- as.double(kr / (vr^1.5))
    diagnostics$skew_f <- as.double(kf / (vf^1.5))
  }
  if (!is.null(clipped)) diagnostics$clipped <- isTRUE(clipped)
  diagnostics
}

.welch_corrected <- function(mr, vr, kr, mf, vf, kf, nr, nf) {
  se2 <- vr / nr + vf / nf
  df <- se2^2 / ((vr / nr)^2 / (nr - 1) + (vf / nf)^2 / (nf - 1))
  nc <- (mf - mr) / sqrt(se2)
  critical <- qt(.975, df)
  upper0 <- .tail_rate(critical, df, nc)
  lower0 <- .tail_rate(critical, df, -nc)
  original <- upper0 + lower0
  a <- (kf / nf^2 - kr / nr^2) / se2^1.5
  correction <- function(x) {
    z <- x - nc
    a * (1 - z^2 + 3 * x * z) * dnorm(z) / 6
  }
  raw_u <- upper0 - correction(critical)
  raw_l <- lower0 + correction(-critical)
  u <- min(1, max(0, raw_u))
  l <- min(1, max(0, raw_l))
  corrected <- min(1, u + l)
  if (any(!is.finite(c(corrected, u, l, a))))
    stop("Nonfinite corrected probability.")
  clipped <- (u != raw_u) || (l != raw_l) || (corrected != u + l)
  list(original = original, corrected = corrected, clipped = clipped)
}

.D_U_NOTE <- "D_u is not uniquely defined when focal latent variance psi != 1."
.GROUP_D_U_NOTE <- "Loadings or thresholds differ between groups; D_u is not reported."

dmacs_scale <- function(params) {
  p <- validate_params(params)
  group_specific <- .group_specific(p)
  common <- p$psi == 1 && !group_specific
  p_f <- if (common) p else .focal_parameters(p)
  r <- .baseline_moments(p, p$theta_r)
  f <- .baseline_moments(p_f, p$theta_f)
  .check_variances(r$variance, f$variance)
  if (common) return(.dmacs(p, r, f))
  list(D_s = (f$mean - r$mean) / sqrt((r$variance + f$variance) / 2),
       D_u = NA_real_, D_u_note = if (group_specific) .GROUP_D_U_NOTE else .D_U_NOTE)
}

evaluate <- function(params, n_r, n_f) {
  .evaluate_validated(validate_params(params), n_r, n_f)
}

.evaluate_validated <- function(p, n_r, n_f) {
  nr <- .sample_size(n_r, "n_r"); nf <- .sample_size(n_f, "n_f")
  p$alpha <- 0
  group_specific <- .group_specific(p)
  common <- p$psi == 1 && !group_specific
  if (common) {
    r <- .baseline_moments(p, p$theta_r)
    f <- .baseline_moments(p, p$theta_f)
    .check_variances(r$variance, f$variance)
    d <- .dmacs(p, r, f)
    p_f <- p
  } else {
    p_f <- .focal_parameters(p)
    r <- .baseline_moments(p, p$theta_r)
    f <- .baseline_moments(p_f, p$theta_f)
    .check_variances(r$variance, f$variance)
    d <- list(D_s = (f$mean - r$mean) / sqrt((r$variance + f$variance) / 2),
              D_u = NA_real_)
  }
  kr <- .risk_k3(p, p$theta_r)
  kf <- .risk_k3(p_f, p$theta_f)
  w <- .welch_corrected(r$mean, r$variance, kr, f$mean, f$variance, kf, nr, nf)
  # Retain the focal loadings, thresholds, and latent variance.
  if (common) {
    f_b <- r
    kf_b <- kr
  } else {
    f_b <- .baseline_moments(p_f, p$theta_r)
    .check_variances(r$variance, f_b$variance)
    kf_b <- .risk_k3(p_f, p$theta_r)
  }
  baseline <- .welch_corrected(r$mean, r$variance, kr, f_b$mean, f_b$variance, kf_b, nr, nf)$corrected
  diag <- .build_diagnostics(
    p$lambda, p$tau, p$theta_r, p$theta_f, p$psi, nr, nf,
    r$variance, f$variance, kr, kf, w$clipped,
    focal = if (group_specific) .focal_parameters(p, scale_loading = FALSE) else NULL
  )
  if (common) {
    return(list(
      D_s = d$D_s, D_u = d$D_u, K = calibration_K(d$D_s, nr, nf),
      original = w$original, corrected = w$corrected, D_tol = tolerable_D(nr, nf, .10),
      baseline = baseline, delta_risk = w$corrected - baseline,
      diagnostics = diag
    ))
  }
  list(
    D_s = d$D_s, D_u = NA_real_, D_u_note = if (group_specific) .GROUP_D_U_NOTE else .D_U_NOTE,
    K = calibration_K(d$D_s, nr, nf),
    original = w$original, corrected = w$corrected, D_tol = tolerable_D(nr, nf, .10),
    baseline = baseline, delta_risk = w$corrected - baseline,
    diagnostics = diag
  )
}

rejection_rate <- function(params, n_r, n_f, method = "corrected") {
  if (length(method) != 1 || !method %in% c("original", "corrected"))
    stop("method must be 'original' or 'corrected'.")
  evaluate(params, n_r, n_f)[[method]]
}
