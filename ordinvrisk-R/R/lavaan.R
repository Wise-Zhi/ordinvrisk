# Two-group lavaan syntax, extraction, and delta-method intervals.

lavaan_syntax <- function(items, factor = "eta") {
  if (!is.character(items) || length(items) < 1L || any(is.na(items)) ||
      any(!nzchar(items)) || any(duplicated(items)))
    stop("items must be a non-empty character vector of unique item names.")
  if (!is.character(factor) || length(factor) != 1L || is.na(factor) || !nzchar(factor))
    stop("factor must be a single non-empty character string.")
  if (factor %in% items)
    stop("factor name must not appear in items.")
  loadings <- paste0(factor, " =~ ",
                     paste0("c(l", seq_along(items), ",l", seq_along(items), ")*", items,
                            collapse = " + "))
  lines <- c(
    loadings,
    paste0(factor, " ~~ c(1,1)*", factor),
    paste0(factor, " ~ c(0,NA)*1"),
    paste0(items, " ~ c(0,0)*1"),
    paste0(items, " ~~ c(1,NA)*", items)
  )
  paste(lines, collapse = "\n")
}

.lavaan_scale_anchor <- function(pt, items, r, f, factor, tau, tolerance = 1e-8) {
  one <- function(group, op, lhs, rhs = "") {
    pt[pt$group == group & pt$op == op & pt$lhs == lhs & pt$rhs == rhs, , drop = FALSE]
  }
  fixed_at <- function(row, value) {
    nrow(row) == 1L && row$free == 0L && is.finite(row$est) && row$est == value
  }
  linked <- function(a, b) {
    nrow(a) == 1L && nrow(b) == 1L && is.finite(a$est) && is.finite(b$est) &&
      abs(a$est - b$est) <= tolerance &&
      (.lavaan_rows_equal(a, b, equalities) ||
       (a$free == 0L && b$free == 0L && a$est == b$est))
  }
  equalities <- pt[pt$op == "==", c("lhs", "rhs"), drop = FALSE]
  if (!fixed_at(one(r, "~~", factor, factor), 1) ||
      !fixed_at(one(r, "~1", factor), 0)) return(FALSE)
  for (j in seq_along(items)) {
    item <- items[j]
    a <- one(r, "=~", factor, item)
    b <- one(f, "=~", factor, item)
    if (!linked(a, b) || a$est <= 0 || b$est <= 0 ||
        !fixed_at(one(r, "~1", item), 0) ||
        !fixed_at(one(f, "~1", item), 0)) next
    common_cut <- vapply(seq_len(ncol(tau[[r]])), function(k) {
      cut <- paste0("t", k)
      linked(one(r, "|", item, cut), one(f, "|", item, cut))
    }, logical(1))
    if (any(diff(tau[[r]][j, ]) <= 0) || any(diff(tau[[f]][j, ]) <= 0)) next
    ref_residual <- one(r, "~~", item, item)
    foc_residual <- one(f, "~~", item, item)
    # With the response origins fixed, a shared cut fixes the common
    # location. Equal fixed residuals or two distinct shared cuts
    # fix the relative response scale. The shared loading then fixes
    # the relative latent scale.
    fixed_residual <- nrow(ref_residual) == 1L && is.finite(ref_residual$est) &&
      ref_residual$est > 0 && fixed_at(ref_residual, ref_residual$est) &&
      fixed_at(foc_residual, ref_residual$est)
    if (sum(common_cut) >= 2L || (fixed_residual && any(common_cut))) return(TRUE)
  }
  FALSE
}

.lavaan_psi_row <- function(pt, group, factor) {
  pt[pt$group == group & pt$op == "~~" & pt$lhs == factor & pt$rhs == factor, , drop = FALSE]
}

.lavaan_rows_equal <- function(a, b, equalities) {
  if (a$free > 0L && a$free == b$free) return(TRUE)
  reached <- c(a$plabel, a$label)
  target <- c(b$plabel, b$label)
  reached <- reached[!is.na(reached) & nzchar(reached)]
  target <- target[!is.na(target) & nzchar(target)]
  repeat {
    if (any(target %in% reached)) return(TRUE)
    next_reached <- union(reached, c(equalities$rhs[equalities$lhs %in% reached],
                                    equalities$lhs[equalities$rhs %in% reached]))
    if (length(next_reached) == length(reached)) return(FALSE)
    reached <- next_reached
  }
}

.lavaan_common_measurement <- function(pt, items, r, f, est, tau, tolerance = 1e-8) {
  if (is.null(pt)) return(FALSE)
  measurement <- pt[pt$op %in% c("=~", "|") & pt$group %in% c(r, f), , drop = FALSE]
  ref <- measurement[measurement$group == r, , drop = FALSE]
  foc <- measurement[measurement$group == f, , drop = FALSE]
  key <- function(rows) paste(rows$op, rows$lhs, rows$rhs)
  if (nrow(ref) != length(items) + length(tau[[r]]) ||
      anyDuplicated(key(ref)) || anyDuplicated(key(foc)) || !setequal(key(ref), key(foc)))
    stop("Cannot match loading and threshold rows across groups.")
  foc <- foc[match(key(ref), key(foc)), , drop = FALSE]
  equalities <- pt[pt$op == "==", c("lhs", "rhs"), drop = FALSE]
  gap <- vapply(seq_len(nrow(ref)), function(i) {
    if (ref$op[i] == "=~")
      return(abs(est[[r]]$lambda[ref$rhs[i], 1] - est[[f]]$lambda[ref$rhs[i], 1]))
    row <- match(ref$lhs[i], items)
    cut <- as.integer(sub("^t", "", ref$rhs[i]))
    abs(tau[[r]][row, cut] - tau[[f]][row, cut])
  }, numeric(1))
  constrained <- vapply(seq_len(nrow(ref)), function(i)
    .lavaan_rows_equal(ref[i, ], foc[i, ], equalities), logical(1))
  conflict <- which(constrained & gap > tolerance)
  if (length(conflict))
    stop("Cross-group equality constraint conflicts with fitted values: ",
         paste(key(ref)[conflict], collapse = ", "), " (tolerance 1e-8).")
  fixed <- ref$free == 0L & foc$free == 0L
  all(gap <= tolerance & (constrained | fixed))
}

# Preserve the independent lavaan coordinates when their estimates coincide.
.lavaan_evaluate <- function(params, n_r, n_f) {
  p <- validate_params(params)
  focal <- intersect(c("lambda_f", "tau_f"), names(params))
  p[focal] <- params[focal]
  .evaluate_validated(p, n_r, n_f)
}

# Check the model assumptions in admission order.
.lavaan_extract <- function(inspect, ordered, tab, reference, vcov_fn = NULL, pt = NULL) {
  est <- inspect("est")
  if (length(est) != 2L) stop("The model must have exactly two groups.")
  if (any(vapply(est, function(g) ncol(g$lambda) != 1L, logical(1))))
    stop("The model must have a single factor.")
  items <- rownames(est[[1]]$lambda)
  if (is.null(items) || !setequal(items, ordered) ||
      !identical(items, rownames(est[[2]]$lambda)))
    stop("All indicators must be ordered, with matching item order in both groups.")
  thresholds <- lapply(1:2, function(g) lapply(items, function(item) {
    rows <- tab[tab$group == g & tab$op == "|" & tab$lhs == item, , drop = FALSE]
    rows$est[order(as.integer(sub("^t", "", rows$rhs)))]
  }))
  counts <- unlist(lapply(thresholds, lengths), use.names = FALSE)
  if (any(counts < 1L) || length(unique(counts)) != 1L)
    stop("All ordered indicators must have the same number of categories in both groups.")
  if (!identical(inspect("options")$parameterization, "theta"))
    stop("The model must use theta parameterization.")
  if (!isTRUE(inspect("converged"))) stop("The model must have converged.")
  if (!isTRUE(inspect("post.check")))
    stop("The model failed admissibility checks (post.check is not TRUE).")
  if (any(!is.finite(unlist(est))) ||
      any(vapply(est, function(g) any(diag(g$theta) <= 0) ||
                   any(diag(g$psi) <= 0), logical(1))))
    stop("The model has an improper solution or nonpositive variances.")
  if (!is.null(vcov_fn)) {
    v <- tryCatch(as.matrix(vcov_fn()), error = function(e) NULL)
    if (is.null(v) || !is.numeric(v) || nrow(v) == 0L || any(!is.finite(v))) {
      reason <- "Parameter covariance matrix (vcov) is unavailable or contains non-finite values."
      stop(structure(list(message = reason, call = NULL),
                     class = c("ordinvrisk_vcov_error", "error", "condition")))
    }
  }
  if (any(vapply(est, function(g) any(g$theta[row(g$theta) != col(g$theta)] != 0), logical(1))))
    stop("The model must have no residual covariances.")
  tau <- lapply(thresholds, function(g) do.call(rbind, g))
  if (any(vapply(est, function(g) any(abs(g$nu) > 1e-8), logical(1))))
    stop("All indicator intercepts must equal zero (tolerance 1e-8).")
  labels <- inspect("group.label")
  if (is.character(reference) && length(reference) == 1L) reference <- match(reference, labels)
  if (!is.numeric(reference) || length(reference) != 1L || is.na(reference) ||
      !reference %in% c(1, 2)) stop("reference must be a group label or the group index 1 or 2.")
  r <- as.integer(reference); f <- 3L - r
  if (abs(est[[r]]$psi[1, 1] - 1) > 1e-8)
    stop("The reference latent variance must equal one (tolerance 1e-8); no rescaling is performed.")
  if (abs(est[[r]]$alpha[1, 1]) > 1e-8)
    stop("The reference latent mean must equal zero (tolerance 1e-8).")
  if (!is.null(pt)) {
    focal_psi <- .lavaan_psi_row(pt, f, colnames(est[[f]]$lambda)[1])
    if (any(focal_psi$free > 0L) &&
        !.lavaan_scale_anchor(pt, items, r, f, colnames(est[[f]]$lambda)[1], tau))
      stop("Focal psi is unidentified without at least one loading constrained equal across groups. ",
           "The anchor also needs fixed zero intercepts, common thresholds and a shared response scale; ",
           "the reference latent mean and variance must be fixed.")
  }
  p <- list(lambda = as.numeric(est[[r]]$lambda[, 1]),
            tau = unname(tau[[r]]), theta_r = as.numeric(diag(est[[r]]$theta)),
            theta_f = as.numeric(diag(est[[f]]$theta)), psi = as.numeric(est[[f]]$psi[1, 1]),
            alpha = as.numeric(est[[f]]$alpha[1, 1]))
  # A validated direct input drops equal focal values. A lavaan fit can still
  # have independent coordinates at a point where the estimates are equal.
  if (.lavaan_common_measurement(pt, items, r, f, est, tau)) return(validate_params(p))
  focal <- list(lambda_f = as.numeric(est[[f]]$lambda[, 1]), tau_f = unname(tau[[f]]))
  validated <- validate_params(c(p, focal))
  validated[names(focal)] <- focal
  validated
}

params_from_lavaan <- function(fit, reference) {
  if (!requireNamespace("lavaan", quietly = TRUE))
    stop("The optional lavaan package is required for this function.")
  if (!inherits(fit, "lavaan")) stop("fit must be a fitted lavaan model.")
  .lavaan_extract(function(key) lavaan::lavInspect(fit, key),
                  lavaan::lavNames(fit, type = "ov.ord"),
                  lavaan::parameterEstimates(fit), reference,
                  vcov_fn = function() lavaan::vcov(fit), pt = lavaan::parTable(fit))
}

.DELTA_KEYS <- c("corrected", "original", "K", "D_s", "D_u")
.DELTA_Z <- 1.959964

.delta_eval_point <- function(params, nr, nf, keys = .DELTA_KEYS) {
  ev <- .lavaan_evaluate(params, nr, nf)
  vapply(keys, function(k) as.numeric(ev[[k]]), numeric(1))
}

.delta_interval_from_map <- function(x_hat, V, map_fn, nr, nf, active_idx = NULL, h = 1e-5,
                                     keys = .DELTA_KEYS) {
  if (is.null(V) || !is.matrix(V) || nrow(V) != length(x_hat) || ncol(V) != length(x_hat) ||
      any(!is.finite(V))) {
    return(list(label = "Unavailable",
                reason = "Covariance matrix is unavailable or contains non-finite values."))
  }
  Vs <- 0.5 * (V + t(V))
  eig <- eigen(Vs, symmetric = TRUE, only.values = TRUE)$values
  if (any(!is.finite(eig)) || max(eig) <= 0 || min(eig) < -1e-8 * max(eig)) {
    return(list(label = "Unavailable",
                reason = "Covariance matrix has a negative eigenvalue below -1e-8 * max eigenvalue."))
  }
  point <- tryCatch(.delta_eval_point(map_fn(x_hat), nr, nf, keys), error = function(e) NULL)
  if (is.null(point) || any(!is.finite(point))) {
    return(list(label = "Unavailable", reason = "Point evaluation failed for delta interval."))
  }
  if (any(point[1:3] <= 0 | point[1:3] >= 1)) {
    return(list(label = "Unavailable",
                reason = "Probability point estimate outside open interval (0, 1)."))
  }
  p_dim <- length(x_hat)
  if (is.null(active_idx)) active_idx <- seq_len(p_dim)
  G <- matrix(0, nrow = length(keys), ncol = p_dim)
  rownames(G) <- keys
  grad_ok <- tryCatch({
    for (idx in active_idx) {
      xp <- x_hat; xp[idx] <- xp[idx] + h
      xm <- x_hat; xm[idx] <- xm[idx] - h
      G[, idx] <- (.delta_eval_point(map_fn(xp), nr, nf, keys) -
                     .delta_eval_point(map_fn(xm), nr, nf, keys)) / (2 * h)
    }
    TRUE
  }, error = function(e) FALSE)
  if (!grad_ok || any(!is.finite(G))) {
    return(list(label = "Unavailable", reason = "Finite-difference gradient evaluation failed."))
  }
  vars <- rowSums((G %*% Vs) * G)
  if (any(!is.finite(vars)) || any(vars < 0)) {
    return(list(label = "Unavailable", reason = "Invalid delta-method variance."))
  }
  outputs <- list()
  for (i in seq_along(keys)) {
    k <- keys[i]
    pt_val <- as.numeric(point[i])
    se <- sqrt(as.numeric(vars[i]))
    if (k %in% c("corrected", "original", "K")) {
      se_logit <- se / (pt_val * (1 - pt_val))
      eta <- log(pt_val / (1 - pt_val))
      ci <- 1 / (1 + exp(-(eta + c(-1, 1) * .DELTA_Z * se_logit)))
    } else if (k == "D_u") {
      se_logit <- NULL
      ci <- c(max(0, pt_val - .DELTA_Z * se), pt_val + .DELTA_Z * se)
    } else {
      se_logit <- NULL
      ci <- pt_val + c(-1, 1) * .DELTA_Z * se
    }
    outputs[[k]] <- list(point = pt_val, se = se, se_logit = se_logit, interval = as.numeric(ci))
  }
  list(label = "Available", point = as.list(point), outputs = outputs)
}

.lavaan_direct_equalities <- function(pt) {
  eq <- pt$op == "=="
  parameter <- pt$group > 0L
  labels <- c(pt$label[parameter], pt$plabel[parameter])
  tokens <- c(pt$lhs[eq], pt$rhs[eq])
  all(grepl("^[[:alpha:].][[:alnum:]_.]*$", tokens) & tokens %in% labels)
}

.lavaan_interval_coordinates <- function(fit, pt) {
  rows <- which(pt$free > 0L)
  ids <- pt$free[rows]
  coefficients <- tryCatch(lavaan::coef(fit), error = function(e) NULL)
  V <- tryCatch(as.matrix(lavaan::vcov(fit)), error = function(e) NULL)
  # lavaan expands the positive free rows in parameter-table order. Check
  # both the coefficient alignment and the covariance axes before collapsing.
  if (!length(rows) || length(coefficients) != length(rows) ||
      !identical(dim(V), rep.int(length(rows), 2L)) ||
      is.null(names(coefficients)) || !identical(names(coefficients), rownames(V)) ||
      !identical(names(coefficients), colnames(V)) ||
      any(!is.finite(c(coefficients, V, pt$est[rows]))) ||
      any(abs(coefficients - pt$est[rows]) > 1e-12)) return(NULL)

  first <- which(!duplicated(ids))
  lookup <- match(ids, ids[first])
  for (positions in split(seq_along(rows), lookup)) {
    if (length(positions) < 2L) next
    if (diff(range(coefficients[positions])) > 1e-12) return(NULL)
    for (a in positions) {
      for (b in positions[positions > a]) {
        row_scale <- min(max(abs(V[a, ])), max(abs(V[b, ])))
        col_scale <- min(max(abs(V[, a])), max(abs(V[, b])))
        if (any(abs(V[a, ] - V[b, ]) > 1e-12 * row_scale) ||
            any(abs(V[, a] - V[, b]) > 1e-12 * col_scale)) return(NULL)
      }
    }
  }
  # Explicit label equalities are already represented in lavaan's constrained
  # covariance. Only positions with the same free ID are collapsed here.
  index <- integer(nrow(pt))
  index[rows] <- lookup
  list(x = as.numeric(coefficients[first]), V = V[first, first, drop = FALSE], index = index)
}

.lavaan_build_mapper <- function(fit, r, p, pt, coordinates) {
  f <- 3L - r
  est <- lavaan::lavInspect(fit, "est")
  items <- rownames(est[[r]]$lambda)
  factor <- colnames(est[[r]]$lambda)[1L]
  pt$free <- coordinates$index
  psi_idx <- .lavaan_psi_row(pt, f, factor)$free
  common <- !any(c("lambda_f", "tau_f") %in% names(p))
  group_indices <- function(g) {
    rows <- pt[pt$group == g, , drop = FALSE]
    loads <- rows[rows$op == "=~" & rows$lhs == factor, , drop = FALSE]
    residuals <- rows[rows$op == "~~" & rows$lhs == rows$rhs, , drop = FALSE]
    tau_rows <- rows[rows$op == "|", , drop = FALSE]
    thresholds <- lapply(items, function(item) {
      item_rows <- tau_rows[tau_rows$lhs == item, , drop = FALSE]
      item_rows$free[order(as.integer(sub("^t", "", item_rows$rhs)))]
    })
    list(lambda = loads$free[match(items, loads$rhs)],
         tau = do.call(rbind, thresholds),
         theta = residuals$free[match(items, residuals$lhs)])
  }
  ir <- group_indices(r)
  iff <- group_indices(f)
  focal <- .focal_parameters(p, scale_loading = FALSE)
  indices <- c(ir, if (!common) iff[c("lambda", "tau")], list(iff$theta, psi_idx))
  active <- sort(unique(as.integer(unlist(indices, use.names = FALSE))))
  active <- active[active > 0L]
  update <- function(base, idx, x) {
    free <- idx > 0L
    base[free] <- x[idx[free]]
    base
  }
  map_fn <- function(x) {
    params <- list(lambda = update(p$lambda, ir$lambda, x),
                   tau = update(p$tau, ir$tau, x),
                   theta_r = update(p$theta_r, ir$theta, x),
                   theta_f = update(p$theta_f, iff$theta, x),
                   psi = update(p$psi, psi_idx, x), alpha = 0)
    if (!common) {
      params$lambda_f <- update(focal$lambda, iff$lambda, x)
      params$tau_f <- update(focal$tau, iff$tau, x)
    }
    params
  }
  keys <- .DELTA_KEYS
  if (!common || p$psi != 1 || any(psi_idx > 0L)) keys <- setdiff(keys, "D_u")
  list(map_fn = map_fn, active = active, keys = keys)
}

risk_from_lavaan <- function(fit, reference, interval = TRUE) {
  p <- tryCatch(params_from_lavaan(fit, reference), ordinvrisk_vcov_error = function(e) {
    if (!isTRUE(interval)) stop(e)
    e
  })
  if (inherits(p, "ordinvrisk_vcov_error"))
    return(list(interval = list(label = "Unavailable", reason = conditionMessage(p))))
  labels <- lavaan::lavInspect(fit, "group.label")
  r <- if (is.character(reference)) match(reference, labels) else as.integer(reference)
  n <- unlist(lavaan::lavInspect(fit, "nobs"), use.names = FALSE)
  nr <- n[r]; nf <- n[3L - r]
  res <- .lavaan_evaluate(p, n_r = nr, n_f = nf)
  if (isTRUE(interval)) {
    pt <- lavaan::parTable(fit)
    if (!.lavaan_direct_equalities(pt)) {
      res$interval <- list(label = "Unavailable", reason = "unsupported equality constraint")
      return(res)
    }
    coordinates <- .lavaan_interval_coordinates(fit, pt)
    if (is.null(coordinates)) {
      res$interval <- list(label = "Unavailable", reason = "parameter coordinates could not be verified")
    } else {
      mapper <- .lavaan_build_mapper(fit, r, p, pt, coordinates)
      res$interval <- .delta_interval_from_map(coordinates$x, coordinates$V, mapper$map_fn,
                                               nr, nf, active_idx = mapper$active, h = 1e-5,
                                               keys = mapper$keys)
    }
  }
  res
}
