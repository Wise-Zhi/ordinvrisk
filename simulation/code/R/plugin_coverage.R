Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  BLIS_NUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)

# Minimal exact JSON serializer (base R)
json_escape <- function(s) {
  s <- gsub("\\", "\\\\", s, fixed = TRUE)
  s <- gsub("\"", "\\\"", s, fixed = TRUE)
  s <- gsub("\n", "\\n", s, fixed = TRUE)
  s <- gsub("\r", "\\r", s, fixed = TRUE)
  s <- gsub("\t", "\\t", s, fixed = TRUE)
  paste0("\"", s, "\"")
}

to_json <- function(x) {
  if (is.null(x)) return("null")
  if (is.logical(x)) {
    if (length(x) == 1L) {
      if (is.na(x)) return("null")
      return(if (x) "true" else "false")
    }
    return(paste0("[", paste(vapply(x, to_json, character(1)), collapse = ","), "]"))
  }
  if (is.numeric(x)) {
    if (length(x) == 1L) {
      if (!is.finite(x)) return("null")
      if (is.integer(x)) return(as.character(x))
      return(sprintf("%.17g", x))
    }
    return(paste0("[", paste(vapply(x, to_json, character(1)), collapse = ","), "]"))
  }
  if (is.character(x)) {
    if (length(x) == 1L) {
      if (is.na(x)) return("null")
      return(json_escape(x))
    }
    return(paste0("[", paste(vapply(x, to_json, character(1)), collapse = ","), "]"))
  }
  if (is.list(x)) {
    nms <- names(x)
    if (is.null(nms)) {
      if (length(x) == 0L) return("[]")
      elems <- vapply(x, to_json, character(1))
      return(paste0("[", paste(elems, collapse = ","), "]"))
    } else {
      if (length(x) == 0L) return("{}")
      pairs <- vapply(seq_along(x), function(i) {
        paste0(json_escape(nms[[i]]), ":", to_json(x[[i]]))
      }, character(1))
      return(paste0("{", paste(pairs, collapse = ","), "}"))
    }
  }
  stop("Unsupported type in to_json: ", class(x)[[1]])
}

atomic_write_json <- function(path, obj, max_retries = 8L) {
  txt <- paste0(to_json(obj), "\n")
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".", Sys.getpid(), ".", sprintf("%.0f", as.numeric(Sys.time()) * 1e6), ".tmp")
  con <- file(tmp, open = "wb")
  writeBin(charToRaw(enc2utf8(txt)), con)
  close(con)
  for (attempt in seq_len(max_retries)) {
    ok <- suppressWarnings(file.rename(tmp, path))
    if (isTRUE(ok)) return(invisible(TRUE))
    Sys.sleep(0.02 * (2 ^ min(attempt - 1L, 5L)))
  }
  stop("Failed to atomically write ", path)
}

ITEMS <- paste0("A", 1:5)

named_params_list <- function(p) {
  out <- list()
  for (j in seq_along(ITEMS)) {
    out[[paste0("lambda_", ITEMS[[j]])]] <- as.numeric(p$lambda[[j]])
  }
  for (j in seq_along(ITEMS)) {
    for (k in seq_len(ncol(p$tau))) {
      out[[paste0("tau_", ITEMS[[j]], "_t", k)]] <- as.numeric(p$tau[j, k])
    }
  }
  for (j in seq_along(ITEMS)) {
    out[[paste0("theta_r_", ITEMS[[j]])]] <- as.numeric(p$theta_r[[j]])
  }
  for (j in seq_along(ITEMS)) {
    out[[paste0("theta_f_", ITEMS[[j]])]] <- as.numeric(p$theta_f[[j]])
  }
  out[["psi"]] <- as.numeric(p$psi)
  out[["alpha"]] <- as.numeric(p$alpha)
  if ("lambda_f" %in% names(p) && !is.null(p$lambda_f)) {
    for (j in seq_along(ITEMS)) {
      out[[paste0("lambda_f_", ITEMS[[j]])]] <- as.numeric(p$lambda_f[[j]])
    }
  }
  if ("tau_f" %in% names(p) && !is.null(p$tau_f)) {
    for (j in seq_along(ITEMS)) {
      for (k in seq_len(ncol(p$tau_f))) {
        out[[paste0("tau_f_", ITEMS[[j]], "_t", k)]] <- as.numeric(p$tau_f[j, k])
      }
    }
  }
  out
}

read_binary_data <- function(data_path, n_r, n_f, model_type) {
  total_bytes <- (n_r + n_f) * 5L
  raw_vec <- readBin(data_path, what = "raw", n = total_bytes)
  if (length(raw_vec) != total_bytes) {
    stop("Binary data length mismatch: expected ", total_bytes, ", got ", length(raw_vec))
  }
  int_vec <- as.integer(raw_vec)
  mat <- matrix(int_vec, nrow = n_r + n_f, ncol = 5L, byrow = TRUE)
  df <- as.data.frame(mat)
  names(df) <- ITEMS
  if (model_type == "equal") {
    df$group <- c(rep("reference", n_r), rep("focal", n_f))
  } else if (model_type == "partial") {
    df$gender <- c(rep(1L, n_r), rep(2L, n_f))
  } else {
    stop("Unknown model_type: ", model_type)
  }
  df
}

is_timeout_message <- function(msg) {
  grepl("elapsed time limit|cpu time limit|\u6d41\u901d\u65f6\u95f4\u9650\u5236|CPU\u65f6\u95f4\u9650\u5236", msg, ignore.case = TRUE)
}

run_one_replication <- function(row, equal_syntax_str, partial_syntax_str) {
  t_cpu0 <- proc.time()[["user.self"]] + proc.time()[["sys.self"]]
  t_wall0 <- proc.time()[["elapsed"]]

  cond_id <- as.integer(row$condition)
  rep_id <- as.integer(row$rep)
  model_type <- as.character(row$model_type)
  n_r <- as.integer(row$n_r)
  n_f <- as.integer(row$n_f)
  data_path <- as.character(row$data_path)
  data_sha <- as.character(row$data_sha256)
  timeout_sec <- as.numeric(row$timeout_sec)
  kind <- as.character(row$kind)

  res <- list(
    cell_id = as.character(row$cell_id),
    condition = cond_id,
    rep = rep_id,
    model_type = model_type,
    n_r = n_r,
    n_f = n_f,
    data_sha256 = data_sha,
    kind = kind,
    category = NULL,
    converged = NULL,
    post_check = NULL,
    fit_error_msg = NULL,
    extract_ok = FALSE,
    extract_error_msg = NULL,
    params = NULL,
    D_s = NULL,
    corrected = NULL,
    interval_status = NULL,
    interval_reason = NULL,
    interval_lower = NULL,
    interval_upper = NULL,
    interval_se = NULL,
    cpu_seconds = 0.0,
    wall_seconds = 0.0
  )

  finish <- function(r) {
    t_cpu1 <- proc.time()[["user.self"]] + proc.time()[["sys.self"]]
    t_wall1 <- proc.time()[["elapsed"]]
    r$cpu_seconds <- max(0.0, as.numeric(t_cpu1 - t_cpu0))
    r$wall_seconds <- max(0.0, as.numeric(t_wall1 - t_wall0))
    r
  }

  df <- tryCatch(read_binary_data(data_path, n_r, n_f, model_type), error = function(e) e)
  if (inherits(df, "error")) {
    res$category <- "fit_error"
    res$fit_error_msg <- paste("Data read error:", conditionMessage(df))
    return(finish(res))
  }

  # 1 & 2. Fit with per-fit elapsed timeout
  fit_t0 <- proc.time()[["elapsed"]]
  fit_res <- tryCatch({
    setTimeLimit(cpu = Inf, elapsed = timeout_sec, transient = TRUE)
    on.exit(setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE), add = TRUE)
    if (model_type == "equal") {
      suppressWarnings(lavaan::cfa(
        equal_syntax_str, data = df, group = "group",
        group.label = c("reference", "focal"), ordered = TRUE,
        estimator = "WLSMV", parameterization = "theta", std.lv = TRUE,
        group.equal = c("loadings", "thresholds")
      ))
    } else {
      suppressWarnings(lavaan::cfa(
        partial_syntax_str, data = df, group = "gender",
        group.label = c("1", "2"), ordered = TRUE,
        estimator = "WLSMV", parameterization = "theta",
        auto.fix.first = FALSE, ceq.simple = TRUE
      ))
    }
  }, error = function(e) e)
  setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE)
  fit_elapsed <- proc.time()[["elapsed"]] - fit_t0

  if (inherits(fit_res, "error")) {
    msg <- conditionMessage(fit_res)
    if (is_timeout_message(msg) || fit_elapsed >= timeout_sec) {
      res$category <- "fit_timeout"
      res$fit_error_msg <- msg
    } else {
      res$category <- "fit_error"
      res$fit_error_msg <- msg
    }
    return(finish(res))
  }

  # 3. Convergence check
  conv <- tryCatch(isTRUE(lavaan::lavInspect(fit_res, "converged")), error = function(e) FALSE)
  res$converged <- conv
  if (!conv) {
    res$category <- "nonconverged"
    return(finish(res))
  }

  # 4. post.check
  pchk <- tryCatch(isTRUE(lavaan::lavInspect(fit_res, "post.check")), error = function(e) FALSE)
  res$post_check <- pchk
  if (!pchk) {
    res$category <- "post_check_false"
    return(finish(res))
  }

  # 5. params_from_lavaan
  p_res <- tryCatch(ordinvrisk::params_from_lavaan(fit_res, reference = 1L), error = function(e) e)
  if (inherits(p_res, "error")) {
    res$category <- "extract_error"
    res$extract_ok <- FALSE
    res$extract_error_msg <- conditionMessage(p_res)
    return(finish(res))
  }
  res$extract_ok <- TRUE
  res$params <- named_params_list(p_res)

  # 6. risk_from_lavaan
  r_res <- tryCatch(ordinvrisk::risk_from_lavaan(fit_res, reference = 1L, interval = TRUE), error = function(e) e)
  if (inherits(r_res, "error")) {
    res$category <- "risk_numeric_error"
    res$extract_error_msg <- paste("risk_from_lavaan error:", conditionMessage(r_res))
    return(finish(res))
  }

  ds_val <- suppressWarnings(as.numeric(r_res$D_s))
  corr_val <- suppressWarnings(as.numeric(r_res$corrected))
  if (length(ds_val) != 1L || !is.finite(ds_val) ||
      length(corr_val) != 1L || !is.finite(corr_val) || corr_val < 0 || corr_val > 1) {
    res$category <- "risk_numeric_error"
    res$D_s <- if (length(ds_val) == 1L && is.finite(ds_val)) ds_val else NULL
    res$corrected <- if (length(corr_val) == 1L && is.finite(corr_val)) corr_val else NULL
    return(finish(res))
  }

  # 7. Usable fit
  res$category <- "usable"
  res$D_s <- ds_val
  res$corrected <- corr_val

  iv <- r_res$interval
  if (!is.null(iv) && identical(iv$label, "Available") && !is.null(iv$outputs$corrected)) {
    co <- iv$outputs$corrected
    lo <- suppressWarnings(as.numeric(co$interval[[1]]))
    hi <- suppressWarnings(as.numeric(co$interval[[2]]))
    se <- suppressWarnings(as.numeric(co$se))
    if (length(lo) == 1L && length(hi) == 1L && is.finite(lo) && is.finite(hi) &&
        lo >= 0 && lo <= 1 && hi >= 0 && hi <= 1 && lo <= hi &&
        length(se) == 1L && is.finite(se) && se >= 0) {
      res$interval_status <- "Available"
      res$interval_reason <- ""
      res$interval_lower <- lo
      res$interval_upper <- hi
      res$interval_se <- se
    } else {
      res$interval_status <- "Unavailable"
      res$interval_reason <- "Non-finite or out-of-[0,1] interval endpoints or SE"
    }
  } else {
    res$interval_status <- "Unavailable"
    res$interval_reason <- if (!is.null(iv) && !is.null(iv$reason)) as.character(iv$reason) else "Unknown unavailable reason"
  }

  finish(res)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(args) == 3L)
  suppressPackageStartupMessages({ library(lavaan); library(ordinvrisk) })
  stopifnot(
    as.character(getRversion()) == "4.6.2",
    as.character(packageVersion("lavaan")) == "0.7.3",
    as.character(packageVersion("ordinvrisk")) == "1.1.3"
  )
  message("lavaan ", packageVersion("lavaan"), " loaded from ", find.package("lavaan"))
  message("ordinvrisk ", packageVersion("ordinvrisk"), " loaded from ", find.package("ordinvrisk"))
  equal_syntax_str <- ordinvrisk::lavaan_syntax(ITEMS)
  partial_syntax_str <- paste(readLines(args[[3]], encoding = "UTF-8", warn = FALSE), collapse = "\n")
  batch_csv <- args[[1]]
  out_json <- args[[2]]
  cells <- read.csv(batch_csv, stringsAsFactors = FALSE)
  results <- vector("list", nrow(cells))
  for (i in seq_len(nrow(cells))) {
    results[[i]] <- run_one_replication(cells[i, , drop = FALSE], equal_syntax_str, partial_syntax_str)
  }
  atomic_write_json(out_json, results)
}

main()
