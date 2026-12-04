# R implementation matching ordinvrisk Python cumulants (probit-normal).
validate_params <- function(params) {
  if (!is.list(params)) stop("Parameters must be a list.")
  if (!is.null(params$link) && !identical(params$link, "probit"))
    stop("Only the probit link is supported.")
  if (!is.null(params$distribution) && params$distribution != "normal")
    stop("Only a normal latent distribution is supported.")
  psi <- params$psi
  if (is.null(psi)) psi <- 1
  if (!is.numeric(psi) || length(psi) != 1 || !is.null(dim(psi)) ||
      !is.finite(psi) || psi <= 0)
    stop("psi must be a finite positive scalar.")
  lam <- params[["lambda"]]
  tau <- params[["tau"]]
  tr <- params$theta_r
  tf <- params$theta_f
  alpha <- params$alpha
  if (is.null(tr)) tr <- rep(1, length(lam))
  if (is.null(alpha)) alpha <- 0
  if (!is.numeric(lam) || !is.null(dim(lam)) || !length(lam) ||
      !is.matrix(tau) || !is.numeric(tau) || nrow(tau) != length(lam) ||
      !is.numeric(tr) || !is.null(dim(tr)) || length(tr) != length(lam) ||
      !is.numeric(tf) || !is.null(dim(tf)) || length(tf) != length(lam) ||
      !is.numeric(alpha) || length(alpha) != 1 || !is.null(dim(alpha)))
    stop("Invalid dimensions: lambda/theta must be vectors and tau a J by C-1 matrix.")
  if (ncol(tau) < 1) stop("At least two categories are required.")
  if (!is.null(params$C) && (length(params$C) != 1 ||
      !is.finite(params$C) || params$C != ncol(tau) + 1))
    stop("C does not match the threshold matrix.")
  if (any(!is.finite(c(lam, tau, tr, tf, alpha))))
    stop("All parameters must be finite.")
  if (any(lam <= 0)) stop("All loadings must be positive.")
  if (any(tr <= 0) || any(tf <= 0)) stop("All residual variances must be positive.")
  if (ncol(tau) > 1 && any(tau[, -1, drop = FALSE] -
      tau[, -ncol(tau), drop = FALSE] <= 0))
    stop("Thresholds for each item must be strictly increasing.")
  validated <- list(lambda = lam, tau = tau, theta_r = tr, theta_f = tf,
                    alpha = as.numeric(alpha), psi = as.numeric(psi), C = ncol(tau) + 1L)
  if ("lambda_f" %in% names(params)) {
    lam_f <- params[["lambda_f"]]
    if (!is.numeric(lam_f) || !is.null(dim(lam_f)) || length(lam_f) != length(lam))
      stop("Focal lambda_f must be a numeric array with reference dimensions.")
    if (any(!is.finite(lam_f))) stop("Focal lambda_f values must be finite.")
    if (any(lam_f <= 0)) stop("Focal loadings (lambda_f) must be greater than zero.")
    if (any(lam_f != lam)) validated$lambda_f <- lam_f
  }
  if ("tau_f" %in% names(params)) {
    tau_f <- params[["tau_f"]]
    if (!is.matrix(tau_f) || !is.numeric(tau_f) || !identical(dim(tau_f), dim(tau)))
      stop("Focal tau_f must be a numeric array with reference dimensions.")
    if (any(!is.finite(tau_f))) stop("Focal tau_f values must be finite.")
    if (ncol(tau_f) > 1 && any(tau_f[, -1, drop = FALSE] <=
        tau_f[, -ncol(tau_f), drop = FALSE]))
      stop("Focal thresholds (tau_f) must be strictly increasing within each item.")
    if (any(tau_f != tau)) validated$tau_f <- tau_f
  }
  validated
}

.group_specific <- function(p) {
  "lambda_f" %in% names(p) || "tau_f" %in% names(p)
}

.focal_parameters <- function(p, scale_loading = TRUE) {
  if ("lambda_f" %in% names(p)) p$lambda <- p[["lambda_f"]]
  if ("tau_f" %in% names(p)) p$tau <- p[["tau_f"]]
  if (scale_loading && p$psi != 1) p$lambda <- p$lambda * sqrt(p$psi)
  p
}

params_from_standardized <- function(std_loading, thresholds, theta_ratio, psi = 1) {
  if (!is.numeric(std_loading) || !is.null(dim(std_loading)) || !length(std_loading))
    stop("std_loading must be a non-empty numeric vector.")
  if (any(!is.finite(std_loading)) || any(std_loading <= 0) || any(std_loading >= 1))
    stop("Each standardized loading must be strictly between 0 and 1.")
  if (!is.matrix(thresholds) || !is.numeric(thresholds) ||
      nrow(thresholds) != length(std_loading) || ncol(thresholds) < 1)
    stop("thresholds must be a J by C-1 numeric matrix matching std_loading.")
  if (!is.numeric(theta_ratio) || !is.null(dim(theta_ratio)) ||
      length(theta_ratio) != length(std_loading))
    stop("theta_ratio must be a numeric vector with the same length as std_loading.")
  scale <- 1 / sqrt(1 - std_loading^2)
  lam <- std_loading * scale
  tau <- thresholds * scale
  validate_params(list(
    lambda = lam,
    tau = tau,
    theta_r = rep(1, length(std_loading)),
    theta_f = theta_ratio,
    alpha = 0,
    psi = psi
  ))
}

# Non-overlapping partials with the final half-even correction used by math.fsum.
# Internal quadrature products are finite; an overflow is a numerical failure.
.fsum <- function(values) {
  partials <- numeric(length(values))
  n <- 0L
  for (x in values) {
    if (!is.finite(x)) stop("Nonfinite summand in precise summation.")
    i <- 0L
    if (n > 0L) for (j in seq_len(n)) {
      y <- partials[j]
      if (abs(x) < abs(y)) { swap <- x; x <- y; y <- swap }
      hi <- x + y
      if (!is.finite(hi)) stop("Overflow in precise summation.")
      lo <- y - (hi - x)
      if (lo != 0) { i <- i + 1L; partials[i] <- lo }
      x <- hi
    }
    n <- i + 1L
    partials[n] <- x
  }
  hi <- 0
  if (n > 0L) {
    hi <- partials[n]; n <- n - 1L
    lo <- 0
    while (n > 0L) {
      x <- hi; y <- partials[n]; n <- n - 1L
      hi <- x + y
      lo <- y - (hi - x)
      if (lo != 0) break
    }
    if (n > 0L && ((lo < 0 && partials[n] < 0) ||
                  (lo > 0 && partials[n] > 0))) {
      y <- lo * 2
      x <- hi + y
      if (y == x - hi) hi <- x
    }
  }
  hi
}

.gh_cache <- new.env(parent = emptyenv())
.quadrature <- function(nodes) {
  key <- as.character(nodes)
  supported <- c("32", "64", "128", "256", "512", "1024", "2048", "4096")
  if (length(key) != 1L || !key %in% supported)
    stop("No Gauss-Hermite table for the requested node count.")
  if (exists(key, envir = .gh_cache, inherits = FALSE)) return(.gh_cache[[key]])
  path <- system.file("extdata", paste0("gh_", key, ".bin"), package = "ordinvrisk", mustWork = TRUE)
  # IEEE 754 little-endian doubles: standard-normal nodes followed by normalized weights.
  values <- readBin(path, "double", n = 2L * nodes, size = 8L, endian = "little")
  if (length(values) != 2L * nodes) stop("Incomplete Gauss-Hermite table.")
  result <- list(x = values[seq_len(nodes)], w = values[nodes + seq_len(nodes)])
  .gh_cache[[key]] <- result
  result
}

.conditional_raw <- function(lam, tau, theta, alpha, eta) {
  center <- rowSums(pnorm((lam * alpha - tau) / sqrt(lam^2 + theta)))
  moments <- matrix(0, length(eta), 4)
  moments[, 1] <- 1
  categories <- 0:ncol(tau)
  for (j in seq_along(lam)) {
    above <- pnorm((outer(eta * lam[j], tau[j, ], "-") / sqrt(theta[j])))
    cumulative <- cbind(0, 1 - above, 1)
    probs <- cumulative[, -1, drop = FALSE] -
      cumulative[, -ncol(cumulative), drop = FALSE]
    item <- cbind(1, vapply(1:3, function(k)
      as.vector(probs %*% ((categories - center[j])^k)), numeric(length(eta))))
    old <- moments
    for (k in 0:3) {
      moments[, k + 1] <- 0
      for (l in 0:k) moments[, k + 1] <- moments[, k + 1] +
        choose(k, l) * old[, l + 1] * item[, k - l + 1]
    }
  }
  list(raw = moments[, 2:4, drop = FALSE], center = sum(center))
}

total_score_moments <- function(params, group) {
  p <- validate_params(params)
  if (length(group) != 1 || !group %in% c("r", "f"))
    stop("group must be 'r' or 'f'.")
  theta <- if (group == "r") p$theta_r else p$theta_f
  if (group == "f") p <- .focal_parameters(p)
  lam <- p$lambda
  alpha <- if (group == "r") 0 else if (p$psi == 1) p$alpha else p$alpha / sqrt(p$psi)
  previous <- NULL
  for (nodes in c(32L, 64L, 128L, 256L, 512L, 1024L, 2048L, 4096L)) {
    q <- .quadrature(nodes)
    conditional <- .conditional_raw(lam, p$tau, theta, alpha, q$x + alpha)
    raw <- vapply(seq_len(3), function(k)
      .fsum(q$w * conditional$raw[, k]), numeric(1))
    m1 <- raw[1]; m2 <- raw[2]; m3 <- raw[3]
    current <- c(conditional$center + m1, m2 - m1^2,
                 m3 - 3 * m2 * m1 + 2 * m1^3)
    if (!is.null(previous) && max(abs(current - previous)) <= 1e-10)
      return(list(mean = current[1] + length(p$lambda),
                  variance = current[2], k3 = current[3]))
    previous <- current
  }
  stop("Gauss-Hermite doubling failed absolute tolerance 1e-10.")
}
