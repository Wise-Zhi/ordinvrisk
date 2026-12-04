Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1",
  BLIS_NUM_THREADS = "1"
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L || !(args[[4]] %in% c("r", "cpp"))) {
  stop("Usage: interval_comparison.R <input.tsv> <output.json> <model.lav> <r|cpp> [library] [sha256]")
}
cells_tsv <- args[[1]]
out_json <- args[[2]]
model_path <- args[[3]]
risk_backend <- args[[4]]
dll_path <- if (length(args) >= 5L) args[[5]] else ""
expected_dll_sha <- if (length(args) >= 6L) args[[6]] else ""

sha256_file_r <- function(path) {
  h <- unname(tools::sha256sum(path))
  if (length(h) != 1L || is.na(h) || !nzchar(h)) stop("tools::sha256sum failed for: ", path)
  tolower(trimws(h))
}

suppressPackageStartupMessages({
  library(lavaan)
  library(ordinvrisk)
})
stopifnot(
  as.character(getRversion()) == "4.6.2",
  as.character(packageVersion("lavaan")) == "0.7.3",
  as.character(packageVersion("ordinvrisk")) == "1.1.1"
)

# Load C++ R DLL by absolute path and verify SHA-256 from getLoadedDLLs() before any computation
loaded_path <- NULL
if (risk_backend == "cpp") {
  dll_abs <- normalizePath(dll_path, winslash = "/", mustWork = TRUE)
  dll_info <- dyn.load(dll_abs)
  dll_name <- dll_info[["name"]]
  loaded_path <- getLoadedDLLs()[[dll_name]][["path"]]
  if (is.null(loaded_path) || !nzchar(loaded_path) || !file.exists(loaded_path)) {
    stop("Failed to resolve loaded DLL path via getLoadedDLLs()")
  }
  if (nzchar(expected_dll_sha)) {
    actual_sha <- sha256_file_r(loaded_path)
    if (!identical(tolower(actual_sha), tolower(expected_dll_sha))) {
      stop(sprintf("Loaded R DLL SHA mismatch: actual=%s expected=%s path=%s", actual_sha, expected_dll_sha, loaded_path))
    }
  }
  rc_gh <- .Call("C_ordinvrisk_init_gh", system.file("extdata", package = "ordinvrisk", mustWork = TRUE))
  if (!identical(as.integer(rc_gh), 0L)) {
    stop("C_ordinvrisk_init_gh failed with code ", rc_gh)
  }

}

ns <- getNamespace("ordinvrisk")
items <- paste0("A", 1:5)
equal_syntax <- lavaan_syntax(items)
partial_syntax <- paste(readLines(model_path, encoding = "UTF-8"), collapse = "\n")

Z_VAL <- 1.959964
H_GRAD <- 1e-5
H_HESS <- 1e-4
H_HESS_CHK <- 2e-4
FIT_TIMEOUT <- 600
D2_PS_TIMEOUT <- 600
PS_MAX_INVALID <- 0.05

cpu_now <- function() {
  pt <- proc.time()
  as.numeric(pt[["user.self"]] + pt[["sys.self"]])
}
wall_now <- function() as.numeric(proc.time()[["elapsed"]])

# Minimal base-R JSON serializer
json_escape <- function(s) {
  s <- gsub("\\\\", "\\\\\\\\", s)
  s <- gsub("\"", "\\\\\"", s)
  s <- gsub("\r", "\\\\r", s)
  s <- gsub("\n", "\\\\n", s)
  s <- gsub("\t", "\\\\t", s)
  paste0("\"", s, "\"")
}

to_json <- function(x) {
  if (is.null(x)) return("null")
  if (is.logical(x) && length(x) == 1L) {
    if (is.na(x)) return("null")
    return(if (x) "true" else "false")
  }
  if (is.numeric(x) && length(x) == 1L) {
    if (!is.finite(x)) return("null")
    return(sprintf("%.17g", x))
  }
  if (is.character(x) && length(x) == 1L) {
    if (is.na(x)) return("null")
    return(json_escape(x))
  }
  if (is.list(x)) {
    nms <- names(x)
    if (is.null(nms)) {
      return(paste0("[", paste(vapply(x, to_json, character(1)), collapse = ","), "]"))
    } else {
      parts <- vapply(seq_along(x), function(i) {
        paste0(json_escape(nms[[i]]), ":", to_json(x[[i]]))
      }, character(1))
      return(paste0("{", paste(parts, collapse = ","), "}"))
    }
  }
  if (is.atomic(x) && length(x) > 1L) {
    return(paste0("[", paste(vapply(as.list(x), to_json, character(1)), collapse = ","), "]"))
  }
  stop("Unsupported type in to_json")
}

atomic_write_text <- function(path, text, max_retries = 8L) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".", Sys.getpid(), ".", sample.int(1e9, 1L), ".tmp")
  con <- file(tmp, open = "wb")
  writeBin(charToRaw(enc2utf8(text)), con)
  close(con)
  retries <- 0L
  for (attempt in seq_len(max_retries)) {
    ok <- suppressWarnings(file.rename(tmp, path))
    if (isTRUE(ok)) return(retries)
    retries <- retries + 1L
    Sys.sleep(0.05 * (2 ^ (attempt - 1L)))
  }
  unlink(tmp)
  stop("atomic_write_text failed for ", path)
}

compute_hessian <- function(theta_hat, g_fn, h = H_HESS, deadline = NULL) {
  p <- length(theta_hat)
  g0 <- g_fn(theta_hat)
  if (!is.finite(g0)) stop("nonfinite_g0")
  H <- matrix(0, nrow = p, ncol = p)
  step_squared <- h * h
  four_step_squared <- 4 * step_squared
  for (i in seq_len(p)) {
    if (!is.null(deadline) && wall_now() > deadline) stop("d2_ps_timeout")
    xp <- theta_hat; xp[i] <- xp[i] + h
    xm <- theta_hat; xm[i] <- xm[i] - h
    gp <- g_fn(xp); gm <- g_fn(xm)
    if (!is.finite(gp) || !is.finite(gm)) stop("nonfinite_hessian_diag")
    H[i, i] <- (gp - 2 * g0 + gm) / step_squared
    if (i > 1L) {
      for (j in seq_len(i - 1L)) {
        if (!is.null(deadline) && bitwAnd(j, 7L) == 0L && wall_now() > deadline) stop("d2_ps_timeout")
        xpp <- theta_hat; xpp[i] <- xpp[i] + h; xpp[j] <- xpp[j] + h
        xpm <- theta_hat; xpm[i] <- xpm[i] + h; xpm[j] <- xpm[j] - h
        xmp <- theta_hat; xmp[i] <- xmp[i] - h; xmp[j] <- xmp[j] + h
        xmm <- theta_hat; xmm[i] <- xmm[i] - h; xmm[j] <- xmm[j] - h
        val <- (g_fn(xpp) - g_fn(xpm) - g_fn(xmp) + g_fn(xmm)) / four_step_squared
        if (!is.finite(val)) stop("nonfinite_hessian_offdiag")
        H[i, j] <- val
        H[j, i] <- val
      }
    }
  }
  list(g0 = g0, H = H)
}

compute_d2 <- function(theta_hat, V_hat, g_fn, grad_g, var_1, h = H_HESS, deadline = NULL) {
  res <- tryCatch(compute_hessian(theta_hat, g_fn, h = h, deadline = deadline), error = function(e) e)
  if (inherits(res, "error")) {
    msg <- conditionMessage(res)
    if (grepl("d2_ps_timeout", msg, fixed = TRUE)) {
      return(list(status = "unavailable", reason = "timeout"))
    }
    return(list(status = "unavailable", reason = paste0("hessian_error: ", msg)))
  }
  H <- res$H
  g0 <- res$g0
  if (any(!is.finite(H))) return(list(status = "unavailable", reason = "nonfinite_hess"))
  HV <- H %*% V_hat
  tr_HV <- sum(diag(HV))
  tr_HV2 <- sum(HV * t(HV))
  c_val <- g0 - 0.5 * tr_HV
  v_val <- var_1 + 0.5 * tr_HV2
  if (!is.finite(c_val) || !is.finite(v_val) || v_val <= 0) {
    return(list(status = "unavailable", reason = "nonpositive_or_nonfinite_d2_var"))
  }
  se <- sqrt(v_val)
  pt <- plogis(c_val)
  ci <- plogis(c_val + c(-1, 1) * Z_VAL * se)
  if (!is.finite(pt) || any(!is.finite(ci)) || ci[1] < 0 || ci[2] > 1 || ci[1] > ci[2]) {
    return(list(status = "unavailable", reason = "invalid_d2_bounds"))
  }
  list(
    status = "available", reason = NULL,
    point = as.numeric(pt), lower = as.numeric(ci[1]), upper = as.numeric(ci[2]),
    c = as.numeric(c_val), v = as.numeric(v_val),
    tr_HV = as.numeric(tr_HV), tr_HV2 = as.numeric(tr_HV2)
  )
}

run_one_L <- function(row, mat, Z_mat) {
  k <- as.integer(row$k)
  r <- as.integer(row$r)
  nr <- as.integer(row$nr)
  nf <- as.integer(row$nf)
  syntax_type <- as.character(row$syntax_type)
  M_ps <- as.integer(row$M_ps)
  run_d2 <- as.logical(row$run_d2)
  run_ps <- as.logical(row$run_ps)
  run_hess_chk <- as.logical(row$run_hessian_check)
  smoke <- as.logical(row$smoke)
  d2_ps_timeout <- if ("d2_ps_timeout" %in% names(row) && is.finite(as.numeric(row$d2_ps_timeout))) {
    as.numeric(row$d2_ps_timeout)
  } else {
    D2_PS_TIMEOUT
  }

  out <- list(
    k = k, r = r, part = "L",
    pre_class = "usable_fit",
    error_message = NULL,
    cpu_fit = 0.0, cpu_d1 = 0.0, cpu_d2 = 0.0, cpu_ps = 0.0, cpu_hess_check = 0.0,
    D1 = list(status = "unplanned"),
    D2 = list(status = "unplanned"),
    PS = list(status = "unplanned"),
    l_regression = NULL,
    hessian_check = NULL
  )

  df <- as.data.frame(mat)
  colnames(df) <- items
  if (syntax_type == "equal") {
    df$group <- c(rep("reference", nr), rep("focal", nf))
  } else {
    df$gender <- c(rep("1", nr), rep("2", nf))
  }

  # 1. Fit with lavaan (600s timeout, scoped to fit only - Fix A)
  t0 <- cpu_now()
  run_fit <- function() {
    setTimeLimit(elapsed = FIT_TIMEOUT, transient = TRUE)
    on.exit(setTimeLimit(elapsed = Inf, transient = FALSE), add = TRUE)
    if (syntax_type == "equal") {
      suppressWarnings(lavaan::cfa(
        equal_syntax, data = df, group = "group",
        group.label = c("reference", "focal"), ordered = items,
        estimator = "WLSMV", parameterization = "theta", std.lv = TRUE,
        group.equal = c("loadings", "thresholds")
      ))
    } else {
      suppressWarnings(lavaan::cfa(
        partial_syntax, data = df, group = "gender",
        group.label = c("1", "2"), ordered = TRUE,
        estimator = "WLSMV", parameterization = "theta",
        auto.fix.first = FALSE, ceq.simple = TRUE
      ))
    }
  }
  fit_res <- tryCatch(
    run_fit(),
    error = function(e) e,
    finally = setTimeLimit(elapsed = Inf, transient = FALSE)
  )
  out$cpu_fit <- cpu_now() - t0

  if (inherits(fit_res, "error")) {
    msg <- conditionMessage(fit_res)
    if (grepl("reached elapsed time limit", msg, fixed = TRUE)) {
      out$pre_class <- "fit_timeout"
    } else {
      out$pre_class <- "fit_error"
    }
    out$error_message <- msg
    for (m in c("D1", "D2", "PS")) out[[m]] <- list(status = "unavailable", reason = out$pre_class)
    return(out)
  }
  fit <- fit_res

  if (!isTRUE(lavaan::lavInspect(fit, "converged"))) {
    out$pre_class <- "not_converged"
    for (m in c("D1", "D2", "PS")) out[[m]] <- list(status = "unavailable", reason = "not_converged")
    return(out)
  }
  if (!isTRUE(lavaan::lavInspect(fit, "post.check"))) {
    out$pre_class <- "post_check_false"
    for (m in c("D1", "D2", "PS")) out[[m]] <- list(status = "unavailable", reason = "post_check_false")
    return(out)
  }

  p_ext <- tryCatch(params_from_lavaan(fit, reference = 1L), error = function(e) e)
  if (inherits(p_ext, "error")) {
    out$pre_class <- "extract_failed"
    out$error_message <- conditionMessage(p_ext)
    for (m in c("D1", "D2", "PS")) out[[m]] <- list(status = "unavailable", reason = paste0("extract_failed: ", out$error_message))
    return(out)
  }

  r_chk <- tryCatch(risk_from_lavaan(fit, reference = 1L, interval = FALSE), error = function(e) e)
  if (inherits(r_chk, "error") ||
      !is.finite(r_chk$corrected) || r_chk$corrected < 0 || r_chk$corrected > 1 ||
      !is.finite(r_chk$D_s)) {
    out$pre_class <- "risk_numeric_failed"
    out$error_message <- if (inherits(r_chk, "error")) conditionMessage(r_chk) else "nonfinite_or_out_of_range"
    for (m in c("D1", "D2", "PS")) out[[m]] <- list(status = "unavailable", reason = out$pre_class)
    return(out)
  }

  # Extract 1.1.1 internal coordinates and mapper (unchanged)
  pt <- lavaan::parTable(fit)
  if (!ns$.lavaan_direct_equalities(pt)) {
    for (m in c("D1", "D2", "PS")) out[[m]] <- list(status = "unavailable", reason = "unsupported_equality_constraint")
    return(out)
  }
  coords <- ns$.lavaan_interval_coordinates(fit, pt)
  if (is.null(coords)) {
    for (m in c("D1", "D2", "PS")) out[[m]] <- list(status = "unavailable", reason = "coordinates_not_verified")
    return(out)
  }
  mapper <- ns$.lavaan_build_mapper(fit, 1L, p_ext, pt, coords)
  active <- mapper$active
  x_base <- coords$x
  theta_hat <- x_base[active]
  V_full <- 0.5 * (coords$V + t(coords$V))
  V_hat <- V_full[active, active, drop = FALSE]
  p_act <- length(theta_hat)

  nr_d <- as.double(nr)
  nf_d <- as.double(nf)

  # C++ accelerated risk function (replaces ONLY ns$.lavaan_evaluate(mapper$map_fn(x), nr, nf)$corrected)
  if (risk_backend == "r") {
    r_fn <- function(theta) {
      x <- x_base
      x[active] <- theta
      as.numeric(ns$.lavaan_evaluate(mapper$map_fn(x), nr, nf)$corrected)
    }
  } else {
    r_fn <- function(theta) {
      x <- x_base
      x[active] <- theta
      pm <- mapper$map_fn(x)
      lam_f <- if ("lambda_f" %in% names(pm)) pm$lambda_f else pm$lambda
      tau_f <- if ("tau_f" %in% names(pm)) pm$tau_f else pm$tau
      res <- .Call(
        "C_ordinvrisk_eval_corrected",
        as.double(pm$lambda), pm$tau, as.double(pm$theta_r),
        as.double(lam_f), tau_f, as.double(pm$theta_f),
        as.double(pm$psi), nr_d, nf_d
      )
      if (res[1L] != 0 || !is.finite(res[2L])) {
        stop(paste0("cpp_risk_error_", as.integer(res[1L])))
      }
      as.numeric(res[2L])
    }
  }
  g_fn <- function(theta) {
    rv <- r_fn(theta)
    if (!is.finite(rv) || rv <= 0 || rv >= 1) stop("r_outside_open_0_1")
    qlogis(rv)
  }

  # 2. D1
  t0 <- cpu_now()
  eig_v <- tryCatch(eigen(V_hat, symmetric = TRUE, only.values = TRUE)$values, error = function(e) NULL)
  grad_g <- NULL
  var_1 <- NA_real_
  if (is.null(eig_v) || any(!is.finite(eig_v)) || max(eig_v) <= 0 || min(eig_v) < -1e-8 * max(eig_v)) {
    out$D1 <- list(status = "unavailable", reason = "V_hat_invalid_eigenvalues")
  } else {
    r0 <- tryCatch(r_fn(theta_hat), error = function(e) NA_real_)
    if (!is.finite(r0) || r0 <= 0 || r0 >= 1) {
      out$D1 <- list(status = "unavailable", reason = "point_outside_open_0_1")
    } else {
      g0 <- qlogis(r0)
      grad_r <- rep(NA_real_, p_act)
      ok_grad <- tryCatch({
        for (i in seq_len(p_act)) {
          xp <- theta_hat; xp[i] <- xp[i] + H_GRAD
          xm <- theta_hat; xm[i] <- xm[i] - H_GRAD
          grad_r[i] <- (r_fn(xp) - r_fn(xm)) / (2 * H_GRAD)
        }
        TRUE
      }, error = function(e) FALSE)
      if (!ok_grad || any(!is.finite(grad_r))) {
        out$D1 <- list(status = "unavailable", reason = "gradient_failed")
      } else {
        grad_g <- grad_r / (r0 * (1 - r0))
        var_1 <- as.numeric(t(grad_g) %*% V_hat %*% grad_g)
        if (!is.finite(var_1) || var_1 <= 0) {
          out$D1 <- list(status = "unavailable", reason = "nonpositive_or_nonfinite_variance")
        } else {
          se_g <- sqrt(var_1)
          ci <- plogis(g0 + c(-1, 1) * Z_VAL * se_g)
          out$D1 <- list(
            status = "available", reason = NULL,
            point = as.numeric(r0), lower = as.numeric(ci[1]), upper = as.numeric(ci[2]),
            se_g = as.numeric(se_g)
          )
        }
      }
    }
  }
  out$cpu_d1 <- cpu_now() - t0

  # Smoke regression check against risk_from_lavaan(..., interval = TRUE)
  if (smoke) {
    pkg_res <- tryCatch(risk_from_lavaan(fit, reference = 1L, interval = TRUE), error = function(e) NULL)
    if (!is.null(pkg_res) && identical(pkg_res$interval$label, "Available") && identical(out$D1$status, "available")) {
      pkg_ci <- as.numeric(pkg_res$interval$outputs$corrected$interval)
      max_diff <- max(abs(c(out$D1$lower, out$D1$upper) - pkg_ci))
      out$l_regression <- list(
        pkg_interval = pkg_ci,
        d1_interval = c(out$D1$lower, out$D1$upper),
        max_abs_diff = as.numeric(max_diff),
        passed = isTRUE(max_diff <= 1e-10)
      )
    } else {
      out$l_regression <- list(
        pkg_label = if (!is.null(pkg_res)) pkg_res$interval$label else "error",
        d1_status = out$D1$status,
        passed = identical(out$D1$status, "unavailable") && (!is.null(pkg_res) && identical(pkg_res$interval$label, "Unavailable"))
      )
    }
  }

  d2_ps_deadline <- wall_now() + d2_ps_timeout

  # 3. D2
  if (run_d2) {
    t0 <- cpu_now()
    if (is.null(grad_g) || !is.finite(var_1)) {
      out$D2 <- list(status = "unavailable", reason = "d1_grad_unavailable")
    } else {
      out$D2 <- compute_d2(theta_hat, V_hat, g_fn, grad_g, var_1, h = H_HESS, deadline = d2_ps_deadline)
    }
    out$cpu_d2 <- cpu_now() - t0
  }

  # 4. PS (Section 2.6: if budget expired during D2, PS is recorded as timeout_not_started)
  if (run_ps) {
    if ((identical(out$D2$status, "unavailable") && identical(out$D2$reason, "timeout")) ||
        wall_now() > d2_ps_deadline) {
      out$PS <- list(status = "unavailable", reason = "timeout_not_started", M = M_ps)
    } else {
      t0 <- cpu_now()
      U <- tryCatch(chol(V_hat), error = function(e) NULL)
      if (is.null(U)) {
        out$PS <- list(status = "unavailable", reason = "V_not_positive_definite", n_invalid = M_ps, M = M_ps)
      } else {
        if (ncol(Z_mat) != p_act || nrow(Z_mat) != M_ps) {
          out$PS <- list(status = "unavailable", reason = paste0("Z_dim_mismatch: ", nrow(Z_mat), "x", ncol(Z_mat), " vs ", M_ps, "x", p_act))
        } else {
          draws <- sweep(Z_mat %*% U, 2L, theta_hat, FUN = "+")
          valid_vals <- numeric(M_ps)
          n_valid <- 0L
          n_invalid <- 0L
          timed_out <- FALSE
          for (m in seq_len(M_ps)) {
            if (bitwAnd(m, 31L) == 0L && wall_now() > d2_ps_deadline) {
              timed_out <- TRUE
              break
            }
            val <- tryCatch(r_fn(draws[m, ]), error = function(e) NA_real_)
            if (is.finite(val) && val >= 0 && val <= 1) {
              n_valid <- n_valid + 1L
              valid_vals[n_valid] <- val
            } else {
              n_invalid <- n_invalid + 1L
            }
          }
          if (timed_out) {
            out$PS <- list(status = "unavailable", reason = "timeout", n_invalid = n_invalid, M = M_ps)
          } else if (n_invalid / M_ps > PS_MAX_INVALID || n_valid == 0L) {
            out$PS <- list(status = "unavailable", reason = "invalid_rate_gt_5pct",
                           n_invalid = n_invalid, invalid_rate = n_invalid / M_ps, M = M_ps)
          } else {
            vv <- valid_vals[seq_len(n_valid)]
            qs <- as.numeric(quantile(vv, probs = c(0.025, 0.975), type = 7, names = FALSE))
            out$PS <- list(
              status = "available", reason = NULL,
              point = as.numeric(median(vv)),
              lower = qs[1], upper = qs[2],
              n_valid = n_valid, n_invalid = n_invalid,
              invalid_rate = n_invalid / M_ps, M = M_ps
            )
          }
        }
      }
      out$cpu_ps <- cpu_now() - t0
    }
  }

  # 5. Optional Hessian step check (h = 2e-4 vs 1e-4) in smoke mode; timed separately
  if (run_hess_chk && identical(out$D2$status, "available")) {
    t0 <- cpu_now()
    d2_chk <- compute_d2(theta_hat, V_hat, g_fn, grad_g, var_1, h = H_HESS_CHK, deadline = NULL)
    out$cpu_hess_check <- cpu_now() - t0
    if (identical(d2_chk$status, "available")) {
      t1 <- out$D2$tr_HV; t2 <- d2_chk$tr_HV
      s1 <- out$D2$tr_HV2; s2 <- d2_chk$tr_HV2
      out$hessian_check <- list(
        tr_HV_1e4 = t1, tr_HV_2e4 = t2, rel_diff_tr_HV = abs(t2 - t1) / max(abs(t1), 1e-15),
        tr_HV2_1e4 = s1, tr_HV2_2e4 = s2, rel_diff_tr_HV2 = abs(s2 - s1) / max(abs(s1), 1e-15)
      )
    } else {
      out$hessian_check <- list(error = d2_chk$reason)
    }
  }

  out
}

# Main chunk loop (single packed data_bin and z_bin per chunk)
t_wall0 <- wall_now()
t_cpu0 <- cpu_now()
cells <- read.delim(cells_tsv, sep = "\t", stringsAsFactors = FALSE)
results <- vector("list", nrow(cells))

con_d <- file(cells$data_bin[1L], open = "rb")
con_z <- file(cells$z_bin[1L], open = "rb")

for (idx in seq_len(nrow(cells))) {
  row <- cells[idx, ]
  nr <- as.integer(row$nr)
  nf <- as.integer(row$nf)
  n_tot <- nr + nf
  M_ps <- as.integer(row$M_ps)
  p_act <- as.integer(row$p_act)

  raw_d <- readBin(con_d, what = "integer", n = n_tot * 5L, size = 4L, endian = "little")
  mat <- matrix(raw_d, nrow = n_tot, ncol = 5L)

  raw_z <- readBin(con_z, what = "double", n = M_ps * p_act, size = 8L, endian = "little")
  Z_mat <- matrix(raw_z, nrow = M_ps, ncol = p_act)

  results[[idx]] <- tryCatch(
    run_one_L(row, mat, Z_mat),
    error = function(e) {
      list(k = as.integer(row$k), r = as.integer(row$r), part = "L",
           pre_class = "worker_exception", error_message = conditionMessage(e))
    }
  )
}
close(con_d)
close(con_z)

payload <- list(
  chunk_id = basename(cells_tsv),
  part = "L",
  worker_pid = Sys.getpid(),
  loaded_dll_path = loaded_path,
  risk_backend = risk_backend,
  wall_seconds = wall_now() - t_wall0,
  total_cpu_seconds = cpu_now() - t_cpu0,
  results = results
)
retries <- atomic_write_text(out_json, to_json(payload))
cat("DONE", basename(cells_tsv), "retries=", retries, "\n")
