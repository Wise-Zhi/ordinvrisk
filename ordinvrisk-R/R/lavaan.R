# Check the model assumptions in admission order.
.lavaan_extract <- function(inspect, ordered, tab, reference) {
  est <- inspect('est')
  if (length(est) != 2L) stop('The model must have exactly two groups.')
  if (any(vapply(est, function(g) ncol(g$lambda) != 1L, logical(1))))
    stop('The model must have a single factor.')
  items <- rownames(est[[1]]$lambda)
  if (is.null(items) || !setequal(items, ordered) ||
      !identical(items, rownames(est[[2]]$lambda)))
    stop('All indicators must be ordered, with matching item order in both groups.')
  thresholds <- lapply(1:2, function(g) lapply(items, function(item) {
    rows <- tab[tab$group == g & tab$op == '|' & tab$lhs == item, , drop = FALSE]
    rows$est[order(as.integer(sub('^t', '', rows$rhs)))]
  }))
  counts <- unlist(lapply(thresholds, lengths), use.names = FALSE)
  if (any(counts < 1L) || length(unique(counts)) != 1L)
    stop('All ordered indicators must have the same number of categories in both groups.')
  if (!identical(inspect('options')$parameterization, 'theta'))
    stop('The model must use theta parameterization.')
  if (!isTRUE(inspect('converged'))) stop('The model must have converged.')
  if (!isTRUE(inspect('post.check')) ||
      any(!is.finite(unlist(est))) ||
      any(vapply(est, function(g) any(diag(g$theta) <= 0) ||
                   any(diag(g$psi) <= 0), logical(1))))
    stop('The model has an improper solution or nonpositive variances.')
  if (any(vapply(est, function(g) any(g$theta[row(g$theta) != col(g$theta)] != 0), logical(1))))
    stop('The model must have no residual covariances.')
  if (max(abs(est[[1]]$lambda - est[[2]]$lambda)) > 1e-8)
    stop('Both groups must have equal loadings (tolerance 1e-8).')
  tau <- lapply(thresholds, function(g) do.call(rbind, g))
  if (max(abs(tau[[1]] - tau[[2]])) > 1e-8)
    stop('Both groups must have equal thresholds (tolerance 1e-8).')
  if (any(vapply(est, function(g) abs(g$psi[1, 1] - 1) > 1e-8, logical(1))))
    stop('Both latent variances must equal one (tolerance 1e-8); no rescaling is performed.')
  if (any(vapply(est, function(g) any(abs(g$nu) > 1e-8), logical(1))))
    stop('All indicator intercepts must equal zero (tolerance 1e-8).')
  labels <- inspect('group.label')
  if (is.character(reference) && length(reference) == 1L) reference <- match(reference, labels)
  if (!is.numeric(reference) || length(reference) != 1L || is.na(reference) ||
      !reference %in% c(1, 2)) stop('reference must be a group label or the group index 1 or 2.')
  r <- as.integer(reference); f <- 3L - r
  if (abs(est[[r]]$alpha[1, 1]) > 1e-8)
    stop('The reference latent mean must equal zero (tolerance 1e-8).')
  validate_params(list(lambda = as.numeric(est[[r]]$lambda[, 1]),
                       tau = unname(tau[[r]]), theta_r = as.numeric(diag(est[[r]]$theta)),
                       theta_f = as.numeric(diag(est[[f]]$theta)),
                       alpha = as.numeric(est[[f]]$alpha[1, 1])))
}

params_from_lavaan <- function(fit, reference) {
  if (!requireNamespace('lavaan', quietly = TRUE))
    stop('The optional lavaan package is required for this function.')
  if (!inherits(fit, 'lavaan')) stop('fit must be a fitted lavaan model.')
  .lavaan_extract(function(key) lavaan::lavInspect(fit, key),
                  lavaan::lavNames(fit, type = 'ov.ord'),
                  lavaan::parameterEstimates(fit), reference)
}

risk_from_lavaan <- function(fit, reference) {
  p <- params_from_lavaan(fit, reference)
  labels <- lavaan::lavInspect(fit, 'group.label')
  r <- if (is.character(reference)) match(reference, labels) else as.integer(reference)
  n <- unlist(lavaan::lavInspect(fit, 'nobs'), use.names = FALSE)
  evaluate(p, n_r = n[r], n_f = n[3L - r])
}
