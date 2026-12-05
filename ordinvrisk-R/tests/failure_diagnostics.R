library(ordinvrisk)

path <- Sys.getenv("ORDINVRISK_EXPECTED_CASES", unset = "expected_cases.json")
lines <- readLines(path, warn = FALSE)
# The package's parameter parser accepts numeric JSON scalars.
lines <- sub(": true(,?)$", ": 1\\1", lines)
lines <- sub(": false(,?)$", ": 0\\1", lines)
lines <- sub(": null(,?)$", ": \"\"\\1", lines)
cases <- ordinvrisk:::.parse_json(paste(lines, collapse = "\n"))
for (name in names(cases)) {
  p <- cases[[name]]$params
  for (key in c("lambda", "theta_r", "theta_f")) p[[key]] <- unlist(p[[key]])
  p$tau <- do.call(rbind, lapply(p$tau, unlist))
  cases[[name]]$params <- p
}

diagnose <- function(case, fun = evaluate, changes = list()) {
  fun(utils::modifyList(case$params, changes), case$n_r, case$n_f)$diagnostics
}
sizes <- data.frame(nr = c(1000, 2000, 1000, 500, 30, 20),
                    nf = c(2000, 1000, 500, 1000, 15, 20),
                    inside = c(FALSE, FALSE, TRUE, FALSE, TRUE, FALSE))
for (i in seq_len(nrow(sizes))) {
  nr <- sizes$nr[i]
  nf <- sizes$nf[i]
  for (fun in list(evaluate, pooled_risk)) {
    diag <- fun(cases$regular$params, nr, nf)$diagnostics
    stopifnot(identical(diag$in_validated_range, sizes$inside[i]))
    if (nf > nr)
      stopifnot("n_f/n_r=2 > 1: focal group larger than reference group" %in% diag$out_of_range)
    if (nr < 30 || nr > 1000)
      stopifnot(any(startsWith(diag$out_of_range, sprintf("n_r=%d ", nr))))
  }
}
for (name in names(cases)) {
  case <- cases[[name]]
  for (fun in list(evaluate, pooled_risk)) {
    d <- diagnose(case, fun)
    stopifnot(abs(d$E_min - case$E_min) <= 1e-10,
              identical(d$failure_flag, as.logical(case$failure_flag)),
              identical(d$in_validated_range, as.logical(case$in_validated_range)))
    if (identical(fun, evaluate)) stopifnot(identical(d$clipped, as.logical(case$clipped)))
    if (name == "sparse") {
      stopifnot(grepl("smallest expected category count", d$warning, fixed = TRUE),
                endsWith(d$warning, "verify with mc_check()."))
    } else stopifnot(is.null(d$warning))
  }
}

build <- function(tau, nr, nf, clipped) {
  ordinvrisk:::.build_diagnostics(rep(.6, 5), matrix(tau, 5, 1), rep(1, 5), rep(1, 5),
                                  1, nr, nf, 1, 1, 0, 0, clipped)
}
d <- build(0, 30, 15, TRUE)
stopifnot(d$E_min >= 2, d$failure_flag, grepl("clipped", d$warning, fixed = TRUE),
          !grepl("smallest expected category count", d$warning, fixed = TRUE))
d <- build(0, 4, 4, FALSE)
stopifnot(d$E_min == 2, !d$failure_flag)
d <- build(qnorm(1 - 1.999 / 4) * sqrt(.6^2 + 1), 4, 4, FALSE)
stopifnot(abs(d$E_min - 1.999) <= 1e-12, d$failure_flag)
d <- build(2, 20, 10, TRUE)
stopifnot(d$failure_flag, !d$in_validated_range, identical(strsplit(d$warning, "; ", fixed = TRUE)[[1]],
  c("smallest expected category count is below 2",
    "corrected approximation clipped",
    "Analytic approximation may be inaccurate (tail probability clipped or input outside the validated range)",
    "verify with mc_check().")))

regular <- cases$regular
for (fun in list(evaluate, pooled_risk)) {
  d <- diagnose(regular, fun, list(psi = 1.5))
  stopifnot(!d$failure_flag, !d$in_validated_range,
            identical(d$out_of_range, "psi != 1 (focal latent variance checked only in the empirical example)"))
}
p <- cases$sparse$params
p$tau[,] <- 40
error_text <- "The sum-score variance is zero or not finite; risk is undefined."
expect_error <- function(expr) tryCatch({ force(expr); FALSE },
                                       error = function(e) identical(conditionMessage(e), error_text))
stopifnot(expect_error(evaluate(p, 30, 15)), expect_error(pooled_risk(p, 30, 15)),
          expect_error(dmacs_scale(p)))

count <- function(p, nr, nf) {
  group <- function(lam, tau, theta, psi, size) {
    min(vapply(seq_along(lam), function(i) {
      sd <- sqrt(lam[i]^2 * psi + theta[i])
      size * min(diff(c(0, pnorm(tau[i, ] / sd), 1)))
    }, numeric(1)))
  }
  lam_f <- if (is.null(p$lambda_f)) p$lambda else p$lambda_f
  tau_f <- if (is.null(p$tau_f)) p$tau else p$tau_f
  min(group(p$lambda, p$tau, p$theta_r, 1, nr), group(lam_f, tau_f, p$theta_f, p$psi, nf))
}
tau <- regular$params$tau
tau[1:2, ] <- tau[1:2, ] + .3
inputs <- list(sparse = cases$sparse, regular = regular, focal_variance = regular, group_specific = regular)
changes <- list(sparse = list(), regular = list(), focal_variance = list(psi = 1.5),
                group_specific = list(lambda_f = c(.45, .45, .6, .6, .6), tau_f = tau))
rows <- list()
for (name in names(inputs)) {
  case <- inputs[[name]]
  expected <- count(utils::modifyList(case$params, changes[[name]]), case$n_r, case$n_f)
  for (fun_name in c("evaluate", "pooled_risk")) {
    d <- diagnose(case, getExportedValue("ordinvrisk", fun_name), changes[[name]])
    stopifnot(abs(d$E_min - expected) <= 1e-10 * abs(expected))
    rows[[length(rows) + 1L]] <- data.frame(case = name, method = fun_name,
      definition = expected, E_min = d$E_min, failure_flag = d$failure_flag,
      in_validated_range = d$in_validated_range)
  }
}
output <- Sys.getenv("ORDINVRISK_R_DIAGNOSTICS_OUT")
if (nzchar(output)) utils::write.csv(do.call(rbind, rows), output, row.names = FALSE)
