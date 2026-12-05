library(ordinvrisk)

p <- list(
  lambda = c(0.7, 0.6, 0.8, 0.5, 0.75),
  tau = matrix(rep(c(-1.5, -0.5, 0.4, 1.3), each = 5), 5, 4),
  theta_r = rep(1, 5),
  theta_f = c(1.8, 1.4, 1.0, 0.8, 1.2),
  alpha = 0
)

# pooled_risk contract
pr <- pooled_risk(p, 120, 60)
numeric_keys <- c("original", "rescaled", "edgeworth", "h", "df_effective")
stopifnot(identical(names(pr), c(numeric_keys, "diagnostics")))
stopifnot(all(vapply(pr[numeric_keys], function(x) is.numeric(x) && length(x) == 1 &&
                     is.finite(x), logical(1))))
stopifnot(all(c("E_min", "failure_flag", "in_validated_range", "warning") %in%
              names(pr$diagnostics)))
stopifnot(pr$original >= 0 && pr$original <= 1)
stopifnot(pr$rescaled >= 0 && pr$rescaled <= 1)
stopifnot(pr$edgeworth >= 0 && pr$edgeworth <= 1)
stopifnot(pr$h > 0 && pr$df_effective > 0)

# psi = 1 identical to omitted psi
p1 <- p; p1$psi <- 1
stopifnot(identical(evaluate(p, 100, 80), evaluate(p1, 100, 80)))
stopifnot(identical(pooled_risk(p, 100, 80), pooled_risk(p1, 100, 80)))
stopifnot(identical(total_score_moments(p, "r"), total_score_moments(p1, "r")))
stopifnot(identical(total_score_moments(p, "f"), total_score_moments(p1, "f")))
stopifnot(!("D_u_note" %in% names(evaluate(p, 100, 80))))
stopifnot(!("D_u_note" %in% names(evaluate(p1, 100, 80))))

# invalid psi rejected
for (bad_psi in list(0, -1, NaN, Inf, -Inf)) {
  pb <- p; pb$psi <- bad_psi
  stopifnot(inherits(try(validate_params(pb), silent = TRUE), "try-error"))
  stopifnot(inherits(try(evaluate(pb, 50, 50), silent = TRUE), "try-error"))
  stopifnot(inherits(try(pooled_risk(pb, 50, 50), silent = TRUE), "try-error"))
  stopifnot(inherits(try(total_score_moments(pb, "f"), silent = TRUE), "try-error"))
  stopifnot(inherits(try(mc_check(pb, 50, 50, R = 5, seed = 1), silent = TRUE), "try-error"))
}

# psi != 1: D_u is NA_real_ and D_u_note present; focal moments match sqrt(psi) scaling
p_psi <- p; p_psi$psi <- 1.44
ev <- evaluate(p_psi, 100, 80)
stopifnot(is.na(ev$D_u), is.double(ev$D_u), is.character(ev$D_u_note), nchar(ev$D_u_note) > 0)
dm <- dmacs_scale(p_psi)
stopifnot(is.na(dm$D_u), is.double(dm$D_u), is.character(dm$D_u_note), nchar(dm$D_u_note) > 0)
stopifnot(abs(dm$D_s - ev$D_s) <= 1e-12)

p_scl <- p; p_scl$lambda <- p$lambda * 1.2
m_psi <- total_score_moments(p_psi, "f")
m_scl <- total_score_moments(p_scl, "f")
stopifnot(abs(m_psi$mean - m_scl$mean) <= 1e-12)
stopifnot(abs(m_psi$variance - m_scl$variance) <= 1e-12)
stopifnot(abs(m_psi$k3 - m_scl$k3) <= 1e-12)

# mc_check with psi != 1
mc <- mc_check(p_psi, 40, 30, R = 20, seed = 123)
stopifnot(mc$R == 20L, mc$rejected >= 0L, mc$rejected <= 20L)
