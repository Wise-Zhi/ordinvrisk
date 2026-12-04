library(ordinvrisk)

parameters <- function() {
  list(lambda = .7, tau = matrix(c(-.9, -.3, .4, 1.2), nrow = 1),
       theta_r = 1, theta_f = 1.2)
}

expect_error <- function(p, key, fragment) {
  message <- tryCatch({ validate_params(p); "" }, error = conditionMessage)
  stopifnot(grepl("Focal", message, fixed = TRUE), grepl(key, message, fixed = TRUE),
            grepl(fragment, message, fixed = TRUE))
}

for (bad in list(numeric(), matrix(.7), "bad")) {
  p <- parameters(); p$lambda_f <- bad
  expect_error(p, "lambda_f", "reference dimensions")
}
for (bad in list(0, -1)) {
  p <- parameters(); p$lambda_f <- bad
  expect_error(p, "lambda_f", "greater than zero")
}
p <- parameters(); p$lambda_f <- Inf
expect_error(p, "lambda_f", "finite")
for (bad in list(matrix(1), c(-.9, -.3, .4, 1.2), matrix(rep("bad", 4), nrow = 1))) {
  p <- parameters(); p$tau_f <- bad
  expect_error(p, "tau_f", "reference dimensions")
}
p <- parameters(); p$tau_f <- matrix(c(-1, 0, NaN, 2), nrow = 1)
expect_error(p, "tau_f", "finite")
for (bad in list(c(-1, 0, 0, 2), c(-1, 1, 0, 2))) {
  p <- parameters(); p$tau_f <- matrix(bad, nrow = 1)
  expect_error(p, "tau_f", "strictly increasing")
}

moments <- function(lam, tau, theta, psi) {
  probability <- diff(c(0, pnorm(as.numeric(tau) / sqrt(psi * lam^2 + theta)), 1))
  scores <- seq_along(probability)
  mean <- sum(probability * scores)
  c(mean, sum(probability * (scores - mean)^2), sum(probability * (scores - mean)^3))
}

nr <- 40; nf <- 65
failures <- character()
probe <- function(name, expression) {
  tryCatch(force(expression), error = function(error) {
    message <- paste(name, conditionMessage(error), sep = ": ")
    cat("GROUP_TEST_FAILURE ", message, "\n", sep = "")
    failures <<- c(failures, message)
  })
}
for (configuration in c("loadings", "thresholds", "both", "psi")) {
  p <- parameters()
  if (configuration != "thresholds") p$lambda_f <- 1.4
  if (configuration != "loadings") p$tau_f <- matrix(c(-.5, .1, .8, 1.6), nrow = 1)
  p$psi <- if (configuration == "psi") 1.44 else 1
  lf <- if (is.null(p$lambda_f)) p$lambda else p$lambda_f
  tf <- if (is.null(p$tau_f)) p$tau else p$tau_f
  r <- moments(p$lambda, p$tau, p$theta_r, 1)
  f <- moments(lf, tf, p$theta_f, p$psi)
  ds <- (f[1] - r[1]) / sqrt((r[2] + f[2]) / 2)
  h <- sqrt(((nr - 1) * r[2] + (nf - 1) * f[2]) / (nr + nf - 2) *
            (1/nr + 1/nf) / (r[2]/nr + f[2]/nf))
  probe(paste("total_score_moments", configuration), {
    stopifnot(max(abs(unlist(total_score_moments(p, "f")) - f)) <= 1e-10)
  })
  probe(paste("evaluate", configuration), {
    ev <- evaluate(p, nr, nf)
    stopifnot(abs(ev$D_s - ds) <= 1e-10, is.na(ev$D_u), nzchar(ev$D_u_note),
              abs(dmacs_scale(p)$D_s - ds) <= 1e-10,
              identical(rejection_rate(p, nr, nf), ev$corrected))
  })
  probe(paste("pooled_risk", configuration), {
    stopifnot(abs(pooled_risk(p, nr, nf)$h - h) <= 1e-10)
  })
}

draw_one <- function(n, lam, tau, theta, psi) {
  latent <- rnorm(n) * (lam * sqrt(psi)) + rnorm(n) * sqrt(theta)
  1 + rowSums(outer(latent, as.numeric(tau), `>`))
}

for (config in c("loadings", "thresholds")) {
  p <- parameters()
  if (config == "loadings") p$lambda_f <- 1.4
  if (config == "thresholds") p$tau_f <- matrix(c(-.4, .2, .9, 1.7), nrow = 1)
  p$psi <- 1.44
  lf <- if (is.null(p$lambda_f)) p$lambda else p$lambda_f
  tf <- if (is.null(p$tau_f)) p$tau else p$tau_f
  probe(paste("mc_check", config), {
    mc <- mc_check(p, nr, nf, 20, 20261154, export_totals = TRUE)
    set.seed(20261154, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    for (i in 1:20) {
      reference <- draw_one(nr, p$lambda, p$tau, p$theta_r, 1)
      focal <- draw_one(nf, lf, tf, p$theta_f, p$psi)
      stopifnot(identical(mc$totals$r[i, ], reference), identical(mc$totals$f[i, ], focal))
    }
  })
}

stopifnot(length(failures) == 0L)

p <- parameters(); p$lambda_f <- .8; p$tau_f <- matrix(c(-.8, -.2, .5, 1.3), nrow = 1)
stopifnot(!any(grepl("Preset warning bounds", evaluate(p, 100, 100)$diagnostics$warning,
                    fixed = TRUE)))
p$lambda_f <- 1
stopifnot(grepl("lambda_f / lambda", evaluate(p, 100, 100)$diagnostics$warning, fixed = TRUE))
p$lambda_f <- .8; p$tau_f <- matrix(c(-.9, -.3, .4, 1.8), nrow = 1)
warning <- evaluate(p, 100, 100)$diagnostics$warning
stopifnot(grepl("standardized tau_f", warning, fixed = TRUE), grepl("mc_check()", warning, fixed = TRUE))

if (requireNamespace("lavaan", quietly = TRUE)) {
  data <- read.csv(system.file("extdata", "example.csv", package = "ordinvrisk"))
  items <- paste0("y", 1:5)
  model <- paste(c("eta =~ c(1,.8)*y1 + y2 + y3 + y4 + y5", "eta ~~ c(1,NA)*eta",
                   "eta ~ c(0,0)*1", paste0(items, " ~ c(0,0)*1"),
                   paste0(items, " ~~ c(1,1)*", items)), collapse = "\n")
  fit <- lavaan::cfa(model, data = data, group = "group", group.label = c("reference", "focal"),
                     ordered = items, estimator = "WLSMV", parameterization = "theta",
                     auto.fix.first = FALSE)
  stopifnot(isTRUE(lavaan::lavInspect(fit, "converged")), isTRUE(lavaan::lavInspect(fit, "post.check")))
  message <- tryCatch({ params_from_lavaan(fit, "reference"); "" }, error = conditionMessage)
  stopifnot(grepl("Focal psi is unidentified without at least one loading constrained equal across groups.",
                  message, fixed = TRUE))

  # Independent central-difference SE on lavaan free-parameter coordinates.
  independent_se <- function(fit_obj, h = 1e-5) {
    pt <- lavaan::parTable(fit_obj)
    rows <- which(pt$free > 0L)
    ids <- pt$free[rows]
    first <- which(!duplicated(ids))
    model_slot <- methods::slot(fit_obj, "Model")
    x0 <- lavaan::lav_model_get_parameters(model_slot)
    V <- as.matrix(lavaan::vcov(fit_obj))[first, first, drop = FALSE]
    n <- unlist(lavaan::lavInspect(fit_obj, "nobs"), use.names = FALSE)
    est_at <- function(x) {
      m <- lavaan::lav_model_set_parameters(model_slot, x)
      u <- lavaan::lav_model_get_parameters(m, type = "user")
      pt_u <- pt; pt_u$est <- u
      g_vals <- function(g) {
        sub <- pt_u[pt_u$group == g, , drop = FALSE]
        lam <- sub$est[sub$op == "=~" & sub$lhs == "eta"][match(items, sub$rhs[sub$op == "=~" & sub$lhs == "eta"])]
        tau <- do.call(rbind, lapply(items, function(it) {
          tr <- sub[sub$op == "|" & sub$lhs == it, , drop = FALSE]
          tr$est[order(as.integer(sub("^t", "", tr$rhs)))]
        }))
        th <- sub$est[sub$op == "~~" & sub$lhs == sub$rhs][match(items, sub$lhs[sub$op == "~~" & sub$lhs == sub$rhs])]
        psi <- sub$est[sub$op == "~~" & sub$lhs == "eta" & sub$rhs == "eta"]
        list(lambda = lam, tau = tau, theta = th, psi = psi)
      }
      gr <- g_vals(1L); gf <- g_vals(2L)
      p_eval <- list(lambda = gr$lambda, tau = gr$tau, theta_r = gr$theta,
                     lambda_f = gf$lambda, tau_f = gf$tau, theta_f = gf$theta,
                     psi = gf$psi, alpha = 0)
      ev <- evaluate(p_eval, n[1L], n[2L])
      c(corrected = ev$corrected, original = ev$original, K = ev$K, D_s = ev$D_s)
    }
    G <- matrix(0, nrow = 4L, ncol = length(x0),
                dimnames = list(c("corrected", "original", "K", "D_s"), NULL))
    for (k in seq_along(x0)) {
      xp <- x0; xp[k] <- x0[k] + h
      xm <- x0; xm[k] <- x0[k] - h
      G[, k] <- (est_at(xp) - est_at(xm)) / (2 * h)
    }
    sqrt(diag(G %*% V %*% t(G)))
  }

  # 1. Group-specific loadings and thresholds: interval must be Available and match independent SE.
  partial_model <- paste(c(
    "eta =~ c(l1r,l1f)*y1 + c(l2,l2)*y2 + c(l3,l3)*y3 + c(l4,l4)*y4 + c(l5,l5)*y5",
    "y1 | c(th1_1r,th1_1f)*t1 + c(th1_2r,th1_2f)*t2 + c(th1_3r,th1_3f)*t3",
    "y2 | c(th2_1,th2_1)*t1 + c(th2_2,th2_2)*t2 + c(th2_3,th2_3)*t3",
    "y3 | c(th3_1,th3_1)*t1 + c(th3_2,th3_2)*t2 + c(th3_3,th3_3)*t3",
    "y4 | c(th4_1,th4_1)*t1 + c(th4_2,th4_2)*t2 + c(th4_3,th4_3)*t3",
    "y5 | c(th5_1,th5_1)*t1 + c(th5_2,th5_2)*t2 + c(th5_3,th5_3)*t3",
    "eta ~~ c(1,1)*eta", "eta ~ c(0,NA)*1",
    paste0(items, " ~ c(0,0)*1"), "y1 ~~ c(1,1)*y1",
    paste0(items[-1L], " ~~ c(1,NA)*", items[-1L])
  ), collapse = "\n")
  fit_partial <- lavaan::cfa(partial_model, data = data, group = "group",
                             group.label = c("reference", "focal"), ordered = items,
                             estimator = "WLSMV", parameterization = "theta",
                             auto.fix.first = FALSE, ceq.simple = TRUE)
  stopifnot(isTRUE(lavaan::lavInspect(fit_partial, "converged")),
            isTRUE(lavaan::lavInspect(fit_partial, "post.check")))
  res_partial <- risk_from_lavaan(fit_partial, "reference", interval = TRUE)
  stopifnot(identical(res_partial$interval$label, "Available"), is.na(res_partial$D_u))
  se_partial <- independent_se(fit_partial)
  for (key in names(se_partial)) {
    prod_se <- res_partial$interval$outputs[[key]]$se
    stopifnot(abs(prod_se - se_partial[[key]]) / se_partial[[key]] <= 1e-3)
  }

  # 2. Common-path equal measurement with freely estimated focal psi (common_psi).
  common_psi_model <- paste(c(
    "eta =~ c(l1,l1)*y1 + c(l2,l2)*y2 + c(l3,l3)*y3 + c(l4,l4)*y4 + c(l5,l5)*y5",
    "y1 | c(th1_1,th1_1)*t1 + c(th1_2,th1_2)*t2 + c(th1_3,th1_3)*t3",
    "y2 | c(th2_1,th2_1)*t1 + c(th2_2,th2_2)*t2 + c(th2_3,th2_3)*t3",
    "y3 | c(th3_1,th3_1)*t1 + c(th3_2,th3_2)*t2 + c(th3_3,th3_3)*t3",
    "y4 | c(th4_1,th4_1)*t1 + c(th4_2,th4_2)*t2 + c(th4_3,th4_3)*t3",
    "y5 | c(th5_1,th5_1)*t1 + c(th5_2,th5_2)*t2 + c(th5_3,th5_3)*t3",
    "eta ~~ c(1,NA)*eta", "eta ~ c(0,NA)*1",
    paste0(items, " ~ c(0,0)*1"), paste0(items, " ~~ c(1,NA)*", items)
  ), collapse = "\n")
  fit_cpsi <- lavaan::cfa(common_psi_model, data = data, group = "group",
                          group.label = c("reference", "focal"), ordered = items,
                          estimator = "WLSMV", parameterization = "theta",
                          auto.fix.first = FALSE, ceq.simple = TRUE)
  stopifnot(isTRUE(lavaan::lavInspect(fit_cpsi, "converged")),
            isTRUE(lavaan::lavInspect(fit_cpsi, "post.check")))
  res_cpsi <- risk_from_lavaan(fit_cpsi, "reference", interval = TRUE)
  stopifnot(identical(res_cpsi$interval$label, "Available"), is.na(res_cpsi$D_u))
  se_cpsi <- independent_se(fit_cpsi)
  for (key in names(se_cpsi)) {
    prod_se <- res_cpsi$interval$outputs[[key]]$se
    stopifnot(abs(prod_se - se_cpsi[[key]]) / se_cpsi[[key]] <= 1e-3)
  }

  # 3. Equality constraint with coefficient (coef_eq) returns Unavailable.
  coef_eq_model <- paste(c(
    "eta =~ c(l1r,l1f)*y1 + c(l2r,l2f)*y2 + c(l3,l3)*y3 + c(l4,l4)*y4 + c(l5,l5)*y5",
    "y1 | c(th1_1r,th1_1f)*t1 + c(th1_2r,th1_2f)*t2 + c(th1_3r,th1_3f)*t3",
    "y2 | c(th2_1,th2_1)*t1 + c(th2_2,th2_2)*t2 + c(th2_3,th2_3)*t3",
    "y3 | c(th3_1,th3_1)*t1 + c(th3_2,th3_2)*t2 + c(th3_3,th3_3)*t3",
    "y4 | c(th4_1,th4_1)*t1 + c(th4_2,th4_2)*t2 + c(th4_3,th4_3)*t3",
    "y5 | c(th5_1,th5_1)*t1 + c(th5_2,th5_2)*t2 + c(th5_3,th5_3)*t3",
    "eta ~~ c(1,1)*eta", "eta ~ c(0,NA)*1",
    paste0(items, " ~ c(0,0)*1"), "y1 ~~ c(1,1)*y1",
    paste0(items[-1L], " ~~ c(1,NA)*", items[-1L]),
    "l2r == 2*l2f"
  ), collapse = "\n")
  fit_coef <- lavaan::cfa(coef_eq_model, data = data, group = "group",
                          group.label = c("reference", "focal"), ordered = items,
                          estimator = "WLSMV", parameterization = "theta",
                          auto.fix.first = FALSE, ceq.simple = FALSE)
  stopifnot(isTRUE(lavaan::lavInspect(fit_coef, "converged")),
            isTRUE(lavaan::lavInspect(fit_coef, "post.check")))
  res_coef <- risk_from_lavaan(fit_coef, "reference", interval = TRUE)
  stopifnot(identical(res_coef$interval$label, "Unavailable"),
            identical(res_coef$interval$reason, "unsupported equality constraint"))

  # 4. Corrupted expanded covariance for a shared ID (bad_vcov) returns Unavailable.
  fit_bad <- fit_partial
  pt_bad <- lavaan::parTable(fit_bad)
  shared_ids <- unique(pt_bad$free[pt_bad$free > 0L & duplicated(pt_bad$free)])
  pos_bad <- which(pt_bad$free[pt_bad$free > 0L] == shared_ids[1L])
  vcov_slot <- methods::slot(fit_bad, "vcov")
  vcov_slot$vcov[pos_bad[2L], pos_bad[1L]] <- vcov_slot$vcov[pos_bad[2L], pos_bad[1L]] + 1e-4
  vcov_slot$vcov[pos_bad[1L], pos_bad[2L]] <- vcov_slot$vcov[pos_bad[2L], pos_bad[1L]]
  methods::slot(fit_bad, "vcov") <- vcov_slot
  res_bad <- risk_from_lavaan(fit_bad, "reference", interval = TRUE)
  stopifnot(identical(res_bad$interval$label, "Unavailable"),
            identical(res_bad$interval$reason, "parameter coordinates could not be verified"))
}
