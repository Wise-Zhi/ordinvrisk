# Pooled-variance two-sample t-test rejection approximations.

.group_moments_alpha <- function(lam, tau, theta, alpha) {
  above <- pnorm((lam * alpha - tau) / sqrt(lam^2 + theta))
  mu <- rowSums(above)
  variances <- as.vector(above %*% (2 * seq_len(ncol(tau)) - 1)) - mu^2
  previous <- NULL
  for (nodes in c(32L, 64L, 128L, 256L, 512L, 1024L, 2048L, 4096L)) {
    q <- .quadrature(nodes)
    eta <- q$x + alpha
    cm <- vapply(seq_along(lam), function(j)
      rowSums(pnorm(outer(eta * lam[j], tau[j, ], "-") / sqrt(theta[j]))),
      numeric(length(eta)))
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

.std_cumulants_group <- function(lam, tau, theta, alpha, var_total) {
  if (var_total <= 0) {
    return(list(g1 = 0, g2 = 0, k3 = 0, k4 = 0))
  }
  sd <- sqrt(var_total)
  center <- rowSums(pnorm((lam * alpha - tau) / sqrt(lam^2 + theta)))
  categories <- 0:ncol(tau)
  previous <- NULL
  for (nodes in c(32L, 64L, 128L, 256L, 512L, 1024L, 2048L, 4096L)) {
    q <- .quadrature(nodes)
    eta <- q$x + alpha
    moments <- matrix(0, length(eta), 5)
    moments[, 1] <- 1
    for (j in seq_along(lam)) {
      above <- pnorm(outer(eta * lam[j], tau[j, ], "-") / sqrt(theta[j]))
      cumulative <- cbind(0, 1 - above, 1)
      probs <- cumulative[, -1, drop = FALSE] -
        cumulative[, -ncol(cumulative), drop = FALSE]
      sc <- (categories - center[j]) / sd
      item <- cbind(1, vapply(1:4, function(k)
        as.vector(probs %*% (sc^k)), numeric(length(eta))))
      old <- moments
      for (k in 0:4) {
        moments[, k + 1] <- 0
        for (l in 0:k) {
          moments[, k + 1] <- moments[, k + 1] +
            choose(k, l) * old[, l + 1] * item[, k - l + 1]
        }
      }
    }
    m <- vapply(1:5, function(k) .fsum(q$w * moments[, k]), numeric(1))
    m1 <- m[2]; m2 <- m[3]; m3 <- m[4]; m4 <- m[5]
    g1 <- m3 - 3 * m2 * m1 + 2 * m1^3
    g2 <- m4 - 4 * m3 * m1 - 3 * m2^2 + 12 * m2 * m1^2 - 6 * m1^4
    current <- c(m1, m2 - m1^2, g1, g2)
    if (!is.null(previous) && max(abs(current - previous)) <= 1e-10) {
      return(list(g1 = g1, g2 = g2,
                  k3 = g1 * var_total^1.5,
                  k4 = g2 * var_total^2))
    }
    previous <- current
  }
  stop("standardized cumulant doubling did not reach absolute tolerance 1e-10.")
}

.pooled_c1_cdf <- function(y, delta, a, b) {
  z <- y - delta
  (a * (1 - z * z) + 3 * b * y * z) * dnorm(z) / 6
}

.pooled_c2_cdf <- function(y, delta, a, b, d4, e4, f4) {
  z <- y - delta
  k1_1 <- -0.5 * b
  k2_1 <- -delta * b
  k3_1 <- a - 3 * b
  k1_2 <- 0.375 * delta * f4
  k2_2 <- -e4 + (1 + 0.25 * delta * delta) * f4 + 1.75 * b * b
  k3_2 <- delta * (-1.5 * e4 + 1.5 * f4 + 3.75 * b * b)
  k4_2 <- d4 - 6 * e4 + 3 * f4 - 6 * a * b + 18 * b * b
  c1 <- k1_2
  c2 <- 0.5 * k2_2 + 0.5 * k1_1 * k1_1
  c3 <- k3_2 / 6 + 0.5 * k1_1 * k2_1
  c4 <- k4_2 / 24 + (k1_1 * k3_1) / 6 + 0.125 * k2_1 * k2_1
  c5 <- (k2_1 * k3_1) / 12
  c6 <- (k3_1 * k3_1) / 72
  z2 <- z * z
  H0 <- 1
  H1 <- z
  H2 <- z2 - 1
  H3 <- z * (z2 - 3)
  H4 <- z2 * (z2 - 6) + 3
  H5 <- z * (z2 * (z2 - 10) + 15)
  -dnorm(z) * (c1 * H0 + c2 * H1 + c3 * H2 + c4 * H3 + c5 * H4 + c6 * H5)
}

.pooled_edgeworth <- function(lam, lam_f, tau, tau_f, tr, tf, vr, vf, nr, nf, nu, vp, v, y, delta, u0, l0) {
  r_m4 <- .std_cumulants_group(lam, tau, tr, 0, vr)
  f_m4 <- .std_cumulants_group(lam_f, tau_f, tf, 0, vf)
  k3r <- r_m4$k3; k4r <- r_m4$k4
  k3f <- f_m4$k3; k4f <- f_m4$k4
  wr <- (nr - 1) / (nu * vp)
  wf <- (nf - 1) / (nu * vp)
  a <- (k3f / (nf * nf) - k3r / (nr * nr)) / (v^1.5)
  b <- (wf * k3f / nf - wr * k3r / nr) / sqrt(v)
  d4 <- (k4f / (nf^3) + k4r / (nr^3)) / (v * v)
  e4 <- (wf * k4f / (nf * nf) + wr * k4r / (nr * nr)) / v
  f4 <- wf * wf * k4f / nf + wr * wr * k4r / nr
  du <- -.pooled_c1_cdf(y, delta, a, b) - .pooled_c2_cdf(y, delta, a, b, d4, e4, f4)
  dl <- .pooled_c1_cdf(-y, delta, a, b) + .pooled_c2_cdf(-y, delta, a, b, d4, e4, f4)
  raw_u <- u0 + du
  raw_l <- l0 + dl
  if (is.finite(raw_u) && is.finite(raw_l)) {
    u <- min(1, max(0, raw_u))
    l <- min(1, max(0, raw_l))
    rate <- min(1, u + l)
    list(rate = rate, clipped = (u != raw_u) || (l != raw_l) || (rate != u + l))
  } else {
    list(rate = NaN, clipped = NULL)
  }
}

pooled_risk <- function(params, n_r, n_f) {
  p <- validate_params(params)
  nr <- .sample_size(n_r, "n_r"); nf <- .sample_size(n_f, "n_f")
  lam <- p$lambda; tau <- p$tau; tr <- p$theta_r; tf <- p$theta_f
  focal <- .focal_parameters(p)
  lam_f <- focal$lambda; tau_f <- focal$tau
  r <- .group_moments_alpha(lam, tau, tr, 0)
  f <- .group_moments_alpha(lam_f, tau_f, tf, 0)
  mr <- r$mean; vr <- r$variance
  mf <- f$mean; vf <- f$variance
  .check_variances(vr, vf)
  v <- vr / nr + vf / nf
  nu <- nr + nf - 2
  critical <- qt(.975, nu)
  vp <- ((nr - 1) * vr + (nf - 1) * vf) / nu
  v_p <- vp * (1 / nr + 1 / nf)
  nc_orig <- (mf - mr) / sqrt(v_p)
  orig_rate <- .tail_rate(critical, nu, nc_orig) + .tail_rate(critical, nu, -nc_orig)
  h <- sqrt(v_p / v)
  delta <- (mf - mr) / sqrt(v)
  denom_satt <- (nr - 1) * vr * vr + (nf - 1) * vf * vf
  df_eff <- ((nr - 1) * vr + (nf - 1) * vf)^2 / denom_satt
  y <- h * critical
  u0 <- .tail_rate(y, df_eff, delta)
  l0 <- .tail_rate(y, df_eff, -delta)
  rescaled <- if (is.finite(u0) && is.finite(l0)) min(1, max(0, u0) + max(0, l0)) else NaN
  edgeworth_note <- NULL
  correction <- tryCatch(
    .pooled_edgeworth(lam, lam_f, tau, tau_f, tr, tf, vr, vf, nr, nf, nu, vp, v, y, delta, u0, l0),
    error = function(e) {
      edgeworth_note <<- conditionMessage(e)
      list(rate = NaN, clipped = NULL)
    }
  )
  if (!is.finite(correction$rate) && is.null(edgeworth_note))
    edgeworth_note <- "Edgeworth returned a non-finite rate."
  diagnostics <- .build_diagnostics(
    lam, tau, tr, tf, p$psi, nr, nf, vr, vf, NULL, NULL, correction$clipped,
    focal = if (.group_specific(p)) .focal_parameters(p, scale_loading = FALSE) else NULL
  )
  out <- list(original = orig_rate, rescaled = rescaled, edgeworth = correction$rate,
              h = h, df_effective = df_eff, diagnostics = diagnostics)
  if (!is.null(edgeworth_note)) out$edgeworth_note <- edgeworth_note
  out
}
