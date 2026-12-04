library(ordinvrisk)

expect_error <- function(expr, message) {
  actual <- tryCatch({ force(expr); NULL }, error = conditionMessage)
  stopifnot(identical(actual, message))
}

p <- list(lambda = rep(.6, 5), tau = matrix(rep(c(-1, .5), each = 5), 5),
          theta_r = rep(1, 5), theta_f = c(1, .75, 2, 1, 1), alpha = 0)
for (psi in c(1, 1.5)) {
  p$psi <- psi
  outputs <- function(params) list(evaluate(params, 30, 45), pooled_risk(params, 30, 45),
                                   mc_check(params, 30, 45, 200, 712))
  expected <- outputs(p)
  for (alpha in c(.5, -1)) {
    different_alpha <- p
    different_alpha$alpha <- alpha
    stopifnot(identical(outputs(different_alpha), expected, num.eq = FALSE))
  }
  invariant <- p
  invariant$theta_f <- invariant$theta_r
  stopifnot(identical(expected[[1]]$baseline, evaluate(invariant, 30, 45)$corrected,
                      num.eq = FALSE))
}

normal <- pooled_risk(p, 30, 45)
mock_env <- new.env(parent = environment(pooled_risk))
mock_env$.pooled_edgeworth <- function(...) stop("forced Edgeworth error")
mock_pooled <- pooled_risk
environment(mock_pooled) <- mock_env
fallback <- mock_pooled(p, 30, 45)
keys <- c("original", "rescaled", "h", "df_effective")
stopifnot(is.nan(fallback$edgeworth), identical(fallback$edgeworth_note, "forced Edgeworth error"),
          identical(fallback[keys], normal[keys], num.eq = FALSE))

stopifnot(identical(tolerable_D(30, 15, .05), 0))
expect_error(tolerable_D(30, 15, .049), "e must be in [0.05, 1)")
expect_error(tolerable_D(30, 15, 1), "e must be in [0.05, 1)")

sparse <- list(lambda = .6, tau = matrix(3), theta_r = 1, theta_f = 1)
diag <- evaluate(sparse, 30, 15)$diagnostics
stopifnot(isTRUE(diag$clipped), nzchar(diag$warning))
mc <- mc_check(sparse, 30, 15, 2000, 20261127)
stopifnot(mc$zero_equal + mc$zero_unequal > 0)
sparse$tau[] <- 40
expect_error(evaluate(sparse, 30, 15),
             "The sum-score variance is zero or not finite; risk is undefined.")

converted <- params_from_standardized(.6, matrix(c(-.8, .4), 1), 1.5, psi = 1.25)
stopifnot(abs(converted$lambda - .75) < 1e-12,
          all(abs(converted$tau - matrix(c(-1, .5), 1)) < 1e-12),
          identical(converted$theta_r, 1), identical(converted$theta_f, 1.5),
          identical(converted$psi, 1.25))

path <- tempfile(fileext = ".json")
writeLines('{"lambda":[0.6],"tau":[[0]],"theta_f":[1],"link":"probit","distribution":"normal"}', path)
stopifnot(identical(read_params_json(path)$lambda, .6))
writeLines('{"lambda":[0.6],"tau":[[0]],"theta_f":[1],"distribution":"logistic"}', path)
expect_error(read_params_json(path), "Only a normal latent distribution is supported.")
unlink(path)

if (requireNamespace("lavaan", quietly = TRUE)) {
  example <- read.csv(system.file("extdata", "example.csv", package = "ordinvrisk"))
  items <- paste0("y", 1:5)
  manual <- '
    eta =~ c(l1,l1)*y1 + c(l2,l2)*y2 + c(l3,l3)*y3 +
           c(l4,l4)*y4 + c(l5,l5)*y5
    eta ~~ c(1,1)*eta
    eta ~ c(0,NA)*1
    y1 ~ c(0,0)*1
    y2 ~ c(0,0)*1
    y3 ~ c(0,0)*1
    y4 ~ c(0,0)*1
    y5 ~ c(0,0)*1
    y1 ~~ c(1,NA)*y1
    y2 ~~ c(1,NA)*y2
    y3 ~~ c(1,NA)*y3
    y4 ~~ c(1,NA)*y4
    y5 ~~ c(1,NA)*y5
  '
  fit_model <- function(model) {
    lavaan::cfa(model, data = example, group = "group",
                group.label = c("reference", "focal"), ordered = items,
                estimator = "WLSMV", parameterization = "theta", std.lv = TRUE,
                group.equal = c("loadings", "thresholds"))
  }
  fit <- fit_model(lavaan_syntax(items))
  stopifnot(identical(params_from_lavaan(fit, "reference"),
                      params_from_lavaan(fit_model(manual), "reference"), num.eq = FALSE))
  inspect <- function(key) lavaan::lavInspect(fit, key)
  inadmissible <- function(key) if (key == "post.check") FALSE else inspect(key)
  extract <- getFromNamespace(".lavaan_extract", "ordinvrisk")
  estimates <- lavaan::parameterEstimates(fit)
  expect_error(extract(inadmissible, items, estimates, "reference"),
               "The model failed admissibility checks (post.check is not TRUE).")
  expect_error(extract(inspect, items, estimates, "reference",
                       vcov_fn = function() stop("forced vcov error")),
               "Parameter covariance matrix (vcov) is unavailable or contains non-finite values.")
}
