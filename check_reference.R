#!/usr/bin/env Rscript
# Cross-platform reference calculation and comparison script (R, base-R JSON).

FORMULA_KEYS <- c("D_s", "D_u", "K", "original", "corrected", "D_tol")
DIAGNOSTIC_KEYS <- c("min_category_prob", "var_r", "var_f", "skew_r", "skew_f")
POOLED_KEYS <- c("original", "rescaled", "edgeworth", "h", "df_effective")
EXTRA_KEYS <- c("baseline", "delta_risk", paste0("diagnostics.", DIAGNOSTIC_KEYS),
                paste0("pooled.", POOLED_KEYS))
PROB_KEYS <- c("K", "original", "corrected", "baseline", "pooled.original",
               "pooled.rescaled", "pooled.edgeworth", "diagnostics.min_category_prob")
ABS_TOL <- 1e-9
REL_TOL <- 1e-9
REL_THRESHOLD <- 1e-6

# ---- Minimal self-contained JSON parser (base R only) ----
json_parse <- function(text) {
  chars <- strsplit(text, "", fixed = TRUE)[[1L]]
  n <- length(chars)
  pos <- 1L
  skip <- function() {
    while (pos <= n && chars[pos] %in% c(" ", "\t", "\r", "\n")) pos <<- pos + 1L
  }
  parse_str <- function() {
    if (pos > n || chars[pos] != '"') stop("Expected string")
    pos <<- pos + 1L
    out <- character(0)
    while (pos <= n) {
      ch <- chars[pos]
      pos <<- pos + 1L
      if (ch == '"') return(paste0(out, collapse = ""))
      if (ch == "\\") {
        if (pos > n) stop("Unterminated escape")
        esc <- chars[pos]; pos <<- pos + 1L
        if (esc == '"') out <- c(out, '"')
        else if (esc == "\\") out <- c(out, "\\")
        else if (esc == "/") out <- c(out, "/")
        else if (esc == "n") out <- c(out, "\n")
        else if (esc == "r") out <- c(out, "\r")
        else if (esc == "t") out <- c(out, "\t")
        else if (esc == "b") out <- c(out, "\b")
        else if (esc == "f") out <- c(out, "\f")
        else if (esc == "u") {
          hex <- paste0(chars[pos:(pos + 3L)], collapse = "")
          pos <<- pos + 4L
          out <- c(out, intToUtf8(strtoi(hex, base = 16L)))
        } else out <- c(out, esc)
      } else {
        out <- c(out, ch)
      }
    }
    stop("Unterminated string")
  }
  parse_val <- function() {
    skip()
    if (pos > n) stop("Unexpected EOF")
    ch <- chars[pos]
    if (ch == '"') return(parse_str())
    if (ch == "{") {
      pos <<- pos + 1L
      skip()
      res <- list()
      if (pos <= n && chars[pos] == "}") { pos <<- pos + 1L; return(res) }
      repeat {
        skip()
        k <- parse_str()
        skip()
        if (pos > n || chars[pos] != ":") stop("Expected ':'")
        pos <<- pos + 1L
        res[[k]] <- parse_val()
        skip()
        if (pos > n) stop("Unexpected EOF in object")
        ch <- chars[pos]; pos <<- pos + 1L
        if (ch == "}") break
        if (ch != ",") stop("Expected ',' or '}'")
      }
      return(res)
    }
    if (ch == "[") {
      pos <<- pos + 1L
      skip()
      res <- list()
      if (pos <= n && chars[pos] == "]") { pos <<- pos + 1L; return(res) }
      repeat {
        res[[length(res) + 1L]] <- parse_val()
        skip()
        if (pos > n) stop("Unexpected EOF in array")
        ch <- chars[pos]; pos <<- pos + 1L
        if (ch == "]") break
        if (ch != ",") stop("Expected ',' or ']'")
      }
      return(res)
    }
    if (ch == "t" && paste0(chars[pos:(pos + 3L)], collapse = "") == "true") {
      pos <<- pos + 4L; return(TRUE)
    }
    if (ch == "f" && paste0(chars[pos:(pos + 4L)], collapse = "") == "false") {
      pos <<- pos + 5L; return(FALSE)
    }
    if (ch == "n" && paste0(chars[pos:(pos + 3L)], collapse = "") == "null") {
      pos <<- pos + 4L; return(NULL)
    }
    start <- pos
    while (pos <= n && grepl("^[0-9eE.+\\-]$", chars[pos])) pos <<- pos + 1L
    tok <- paste0(chars[start:(pos - 1L)], collapse = "")
    num <- suppressWarnings(as.numeric(tok))
    if (is.na(num)) stop(paste("Invalid token:", tok))
    num
  }
  val <- parse_val()
  skip()
  if (pos <= n) stop("Trailing characters in JSON")
  val
}

json_escape <- function(s) {
  s <- gsub("\\", "\\\\", s, fixed = TRUE)
  s <- gsub('"', '\\"', s, fixed = TRUE)
  s <- gsub("\n", "\\n", s, fixed = TRUE)
  s <- gsub("\r", "\\r", s, fixed = TRUE)
  s <- gsub("\t", "\\t", s, fixed = TRUE)
  paste0('"', s, '"')
}

json_encode <- function(x, indent = 0L) {
  pad <- paste(rep("  ", indent), collapse = "")
  pad_in <- paste(rep("  ", indent + 1L), collapse = "")
  if (is.null(x)) return("null")
  if (is.logical(x) && length(x) == 1L) {
    if (is.na(x)) return("null")
    return(if (x) "true" else "false")
  }
  if (is.character(x) && length(x) == 1L) {
    if (is.na(x)) return("null")
    return(json_escape(x))
  }
  if (is.numeric(x) && length(x) == 1L && is.null(dim(x))) {
    if (is.nan(x)) return('"NaN"')
    if (is.na(x)) return("null")
    if (is.infinite(x)) return(if (x > 0) '"Inf"' else '"-Inf"')
    return(sprintf("%.17g", x))
  }
  if (is.matrix(x)) {
    rows <- lapply(seq_len(nrow(x)), function(i) as.list(as.numeric(x[i, ])))
    return(json_encode(rows, indent))
  }
  if (!is.list(x)) {
    x <- as.list(x)
  }
  nms <- names(x)
  if (!is.null(nms) && length(x) > 0L) {
    items <- vapply(seq_along(x), function(i) {
      paste0(pad_in, json_escape(nms[i]), ": ", json_encode(x[[i]], indent + 1L))
    }, character(1))
    return(paste0("{\n", paste(items, collapse = ",\n"), "\n", pad, "}"))
  }
  if (length(x) == 0L) {
    return(if (!is.null(nms)) "{}" else "[]")
  }
  items <- vapply(x, function(el) paste0(pad_in, json_encode(el, indent + 1L)), character(1))
  paste0("[\n", paste(items, collapse = ",\n"), "\n", pad, "]")
}

write_json <- function(obj, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(json_encode(obj, 0L), con = path, useBytes = TRUE)
}

is_finite_num <- function(v) {
  is.numeric(v) && length(v) == 1L && !is.na(v) && is.finite(v)
}

flatten_numeric <- function(obj, prefix = "") {
  out <- numeric(0)
  if (is.list(obj)) {
    nms <- names(obj)
    for (i in seq_along(obj)) {
      if (!is.null(nms) && nzchar(nms[i])) {
        sub <- if (nzchar(prefix)) paste0(prefix, ".", nms[i]) else nms[i]
      } else {
        sub <- paste0(prefix, "[", i - 1L, "]")
      }
      out <- c(out, flatten_numeric(obj[[i]], sub))
    }
  } else if (is.matrix(obj)) {
    for (r in seq_len(nrow(obj))) {
      for (c in seq_len(ncol(obj))) {
        sub <- paste0(prefix, "[", r - 1L, "][", c - 1L, "]")
        out[sub] <- as.numeric(obj[r, c])
      }
    }
  } else if (is.numeric(obj)) {
    if (length(obj) == 1L) {
      out[prefix] <- as.numeric(obj)
    } else {
      for (i in seq_along(obj)) {
        sub <- paste0(prefix, "[", i - 1L, "]")
        out[sub] <- as.numeric(obj[i])
      }
    }
  }
  out
}

compare_numeric_objs <- function(cur_obj, ref_obj) {
  c_map <- flatten_numeric(cur_obj)
  r_map <- flatten_numeric(ref_obj)
  keys <- intersect(names(c_map), names(r_map))
  max_abs <- 0.0
  max_rel <- 0.0
  for (k in keys) {
    cv <- c_map[[k]]; rv <- r_map[[k]]
    if (is.finite(cv) && is.finite(rv)) {
      ad <- abs(cv - rv)
      if (ad > max_abs) max_abs <- ad
      if (abs(rv) > 0.0) {
        rd <- ad / abs(rv)
        if (rd > max_rel) max_rel <- rd
      }
    }
  }
  list(compared_count = length(keys), max_abs_diff = max_abs, max_rel_diff = max_rel)
}

to_r_params <- function(p) {
  tau_rows <- lapply(p$tau, function(r) as.numeric(unlist(r, use.names = FALSE)))
  tau_mat <- do.call(rbind, tau_rows)
  result <- list(
    lambda = as.numeric(unlist(p$lambda, use.names = FALSE)),
    tau = unname(tau_mat),
    theta_r = as.numeric(unlist(p$theta_r, use.names = FALSE)),
    theta_f = as.numeric(unlist(p$theta_f, use.names = FALSE)),
    alpha = as.numeric(p$alpha),
    psi = if (is.null(p$psi)) 1 else as.numeric(p$psi)
  )
  if (!is.null(p$lambda_f))
    result$lambda_f <- as.numeric(unlist(p$lambda_f, use.names = FALSE))
  if (!is.null(p$tau_f)) {
    focal_rows <- lapply(p$tau_f, function(row) as.numeric(unlist(row, use.names = FALSE)))
    result$tau_f <- unname(do.call(rbind, focal_rows))
  }
  result
}

compute_current <- function(inputs_path) {
  inputs_text <- paste(readLines(inputs_path, encoding = "UTF-8", warn = FALSE), collapse = "\n")
  inputs <- json_parse(inputs_text)

  formula_res <- list()
  for (cs in inputs$cases) {
    cid <- cs$id
    p <- to_r_params(cs$params)
    expanded <- isTRUE(cs$check_pooled)
    res <- tryCatch({
      nr <- as.numeric(cs$n_r)
      nf <- as.numeric(cs$n_f)
      ev <- ordinvrisk::evaluate(p, n_r = nr, n_f = nf)
      out <- list()
      for (k in FORMULA_KEYS) out[[k]] <- as.numeric(ev[[k]])
      if (expanded) {
        if (is.na(out$D_u) && (p$psi != 1 || !is.null(p$lambda_f) || !is.null(p$tau_f)))
          out$D_u <- "not_applicable"
        pooled <- ordinvrisk::pooled_risk(p, nr, nf)
        out <- c(out, ev[c("baseline", "delta_risk")],
                 setNames(ev$diagnostics[DIAGNOSTIC_KEYS], paste0("diagnostics.", DIAGNOSTIC_KEYS)),
                 setNames(pooled[POOLED_KEYS], paste0("pooled.", POOLED_KEYS)))
      }
      out
    }, error = function(e) {
      out <- list(error = conditionMessage(e))
      keys <- if (expanded) c(FORMULA_KEYS, EXTRA_KEYS) else FORMULA_KEYS
      for (k in keys) out[[k]] <- "numerical_failure"
      out
    })
    formula_res[[cid]] <- res
  }

  has_lavaan <- requireNamespace("lavaan", quietly = TRUE)
  lavaan_ver <- if (has_lavaan) as.character(utils::packageVersion("lavaan")) else "not_applicable"
  if (has_lavaan) {
    lavaan_res <- tryCatch({
      ex_csv <- system.file("extdata", "example.csv", package = "ordinvrisk")
      dat <- utils::read.csv(ex_csv)
      dat$group <- factor(dat$group, levels = c("reference", "focal"))
      model <- "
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
      "
      fit <- lavaan::cfa(
        model, data = dat, group = "group",
        group.label = c("reference", "focal"),
        ordered = paste0("y", 1:5), estimator = "WLSMV",
        parameterization = "theta", std.lv = TRUE,
        group.equal = c("loadings", "thresholds")
      )
      extracted <- ordinvrisk::params_from_lavaan(fit, reference = "reference")
      risk <- ordinvrisk::risk_from_lavaan(fit, reference = "reference")
      list(
        status = "Available",
        lavaan_version = lavaan_ver,
        params_from_lavaan = list(
          lambda = as.numeric(extracted$lambda),
          tau = extracted$tau,
          theta_r = as.numeric(extracted$theta_r),
          theta_f = as.numeric(extracted$theta_f),
          alpha = as.numeric(extracted$alpha)
        ),
        risk_from_lavaan = lapply(FORMULA_KEYS, function(k) as.numeric(risk[[k]])) |> stats::setNames(FORMULA_KEYS)
      )
    }, error = function(e) {
      list(
        status = "Estimation failed",
        error = conditionMessage(e),
        lavaan_version = lavaan_ver,
        params_from_lavaan = "not_applicable",
        risk_from_lavaan = "not_applicable"
      )
    })
  } else {
    lavaan_res <- list(
      status = "not_applicable",
      lavaan_version = "not_applicable",
      params_from_lavaan = "not_applicable",
      risk_from_lavaan = "not_applicable"
    )
  }

  si <- Sys.info()
  list(
    language = "r",
    environment = list(
      r_version = R.version.string,
      sysname = unname(si[["sysname"]]),
      machine = unname(si[["machine"]]),
      ordinvrisk_version = as.character(utils::packageVersion("ordinvrisk")),
      lavaan_available = has_lavaan,
      lavaan_version = lavaan_ver
    ),
    formula = formula_res,
    lavaan = lavaan_res
  )
}

compare_formula_value <- function(key, cur_val, ref_val) {
  if (identical(cur_val, "not_applicable") || identical(ref_val, "not_applicable")) {
    return(list(status = "not_compared", current = cur_val, reference = ref_val, abs_diff = NULL, rel_diff = NULL, ref_below_1e6 = FALSE))
  }
  if (!is_finite_num(cur_val) || !is_finite_num(ref_val)) {
    return(list(status = "numerical_failure", current = cur_val, reference = ref_val, abs_diff = NULL, rel_diff = NULL, ref_below_1e6 = FALSE))
  }
  cur_f <- as.numeric(cur_val)
  ref_f <- as.numeric(ref_val)
  if (key %in% PROB_KEYS && (cur_f < 0.0 || cur_f > 1.0 || ref_f < 0.0 || ref_f > 1.0)) {
    return(list(status = "numerical_failure", current = cur_f, reference = ref_f, abs_diff = abs(cur_f - ref_f), rel_diff = NULL, ref_below_1e6 = abs(ref_f) < REL_THRESHOLD))
  }
  abs_diff <- abs(cur_f - ref_f)
  rel_diff <- if (abs(ref_f) > 0.0) abs_diff / abs(ref_f) else if (abs_diff == 0.0) 0.0 else NULL
  ref_below <- abs(ref_f) < REL_THRESHOLD
  ok <- (abs_diff <= ABS_TOL) || (abs(ref_f) >= REL_THRESHOLD && !is.null(rel_diff) && rel_diff <= REL_TOL)
  list(
    status = if (ok) "consistent" else "inconsistent",
    current = cur_f,
    reference = ref_f,
    abs_diff = abs_diff,
    rel_diff = rel_diff,
    ref_below_1e6 = ref_below
  )
}

compare_results <- function(current, reference, lavaan_ref = NULL) {
  if (is.null(reference$formula) || !is.list(reference$formula)) {
    return(list(report = list(error = "Reference missing 'formula' section.", exit_code = 2L), code = 2L))
  }
  if (is.null(current$formula) || !is.list(current$formula)) {
    return(list(report = list(error = "Current results missing 'formula' section.", exit_code = 2L), code = 2L))
  }

  counts <- list(consistent = 0L, inconsistent = 0L, numerical_failure = 0L, not_compared = 0L, ref_below_1e6 = 0L)
  max_abs <- 0.0
  max_rel <- 0.0
  details <- list()

  for (cid in names(current$formula)) {
    if (!cid %in% names(reference$formula)) {
      return(list(report = list(error = paste("Reference missing formula case:", cid), exit_code = 2L), code = 2L))
    }
    cur_case <- current$formula[[cid]]
    ref_case <- reference$formula[[cid]]
    case_out <- list()
    expanded <- any(EXTRA_KEYS %in% c(names(cur_case), names(ref_case)))
    keys <- if (expanded) c(FORMULA_KEYS, EXTRA_KEYS) else FORMULA_KEYS
    for (k in keys) {
      if (!k %in% names(ref_case)) {
        return(list(report = list(error = paste("Reference missing key", k, "in case", cid), exit_code = 2L), code = 2L))
      }
      if (!k %in% names(cur_case)) {
        return(list(report = list(error = paste("Current missing key", k, "in case", cid), exit_code = 2L), code = 2L))
      }
      entry <- compare_formula_value(k, cur_case[[k]], ref_case[[k]])
      if (expanded && entry$status == "not_compared" && !identical(cur_case[[k]], ref_case[[k]])) {
        entry$status <- "inconsistent"
      }
      case_out[[k]] <- entry
      st <- entry$status
      if (st == "consistent") {
        counts$consistent <- counts$consistent + 1L
      } else if (st == "not_compared") {
        counts$not_compared <- counts$not_compared + 1L
      } else if (st == "numerical_failure") {
        counts$numerical_failure <- counts$numerical_failure + 1L
        counts$inconsistent <- counts$inconsistent + 1L
      } else {
        counts$inconsistent <- counts$inconsistent + 1L
      }
      if (isTRUE(entry$ref_below_1e6)) counts$ref_below_1e6 <- counts$ref_below_1e6 + 1L
      if (!is.null(entry$abs_diff) && entry$abs_diff > max_abs) max_abs <- entry$abs_diff
      if (!is.null(entry$rel_diff) && entry$rel_diff > max_rel) max_rel <- entry$rel_diff
    }
    details[[cid]] <- case_out
  }

  # Lavaan fitting-class comparison (separate; does not affect exit code)
  lav_summary <- list(status = "not_compared", fit_status_differs = FALSE)
  cur_lav <- current$lavaan
  if (!is.null(lavaan_ref) && !is.null(cur_lav)) {
    c_st <- cur_lav$status
    r_st <- lavaan_ref$status
    if (identical(c_st, "not_applicable") || identical(r_st, "not_applicable")) {
      lav_summary <- list(status = "not_compared", fit_status_differs = FALSE, current_status = c_st, reference_status = r_st)
    } else {
      st_diff <- !identical(c_st, r_st)
      p_cmp <- compare_numeric_objs(cur_lav$params_from_lavaan, lavaan_ref$params_from_lavaan)
      r_cmp <- compare_numeric_objs(cur_lav$risk_from_lavaan, lavaan_ref$risk_from_lavaan)
      lav_summary <- list(
        status = if (st_diff) "fit_status_differs" else "compared",
        fit_status_differs = st_diff,
        current_status = c_st,
        reference_status = r_st,
        params_from_lavaan = p_cmp,
        risk_from_lavaan = r_cmp,
        max_abs_diff = max(p_cmp$max_abs_diff, r_cmp$max_abs_diff),
        max_rel_diff = max(p_cmp$max_rel_diff, r_cmp$max_rel_diff)
      )
    }
  }

  code <- if (counts$inconsistent > 0L) 1L else 0L
  report <- list(
    language = "r",
    exit_code = code,
    formula_summary = list(
      counts = counts,
      max_abs_diff = max_abs,
      max_rel_diff = max_rel,
      overall = if (code == 1L) "inconsistent" else "consistent"
    ),
    lavaan_summary = lav_summary,
    formula_details = details,
    environment = current$environment
  )
  list(report = report, code = code)
}

parse_args <- function(argv) {
  opts <- list(
    inputs = "reference_inputs.json",
    reference = NULL,
    lavaan_reference = NULL,
    out = NULL,
    write_reference = NULL,
    write_lavaan_reference = NULL,
    current_json = NULL
  )
  i <- 1L
  while (i <= length(argv)) {
    flag <- argv[i]
    if (flag == "--inputs") { opts$inputs <- argv[i + 1L]; i <- i + 2L }
    else if (flag == "--reference") { opts$reference <- argv[i + 1L]; i <- i + 2L }
    else if (flag == "--lavaan-reference") { opts$lavaan_reference <- argv[i + 1L]; i <- i + 2L }
    else if (flag == "--out") { opts$out <- argv[i + 1L]; i <- i + 2L }
    else if (flag == "--write-reference") { opts$write_reference <- argv[i + 1L]; i <- i + 2L }
    else if (flag == "--write-lavaan-reference") { opts$write_lavaan_reference <- argv[i + 1L]; i <- i + 2L }
    else if (flag == "--current-json") { opts$current_json <- argv[i + 1L]; i <- i + 2L }
    else stop(paste("Unknown argument:", flag))
  }
  if (is.null(opts$out)) stop("--out is required")
  opts
}

main <- function() {
  argv <- commandArgs(trailingOnly = TRUE)
  opts <- tryCatch(parse_args(argv), error = function(e) {
    message(conditionMessage(e))
    quit(save = "no", status = 2L)
  })
  exit_code <- tryCatch({
    if (!is.null(opts$current_json)) {
      txt <- paste(readLines(opts$current_json, encoding = "UTF-8", warn = FALSE), collapse = "\n")
      current <- json_parse(txt)
    } else {
      current <- compute_current(opts$inputs)
    }
    if (!is.null(opts$write_reference)) {
      write_json(list(language = "r", environment = current$environment, formula = current$formula), opts$write_reference)
    }
    if (!is.null(opts$write_lavaan_reference)) {
      write_json(current$lavaan, opts$write_lavaan_reference)
    }
    if (is.null(opts$reference)) {
      write_json(current, opts$out)
      return(0L)
    }
    if (!file.exists(opts$reference)) {
      write_json(list(error = paste("Reference file not found:", opts$reference), exit_code = 2L), opts$out)
      return(2L)
    }
    ref_txt <- paste(readLines(opts$reference, encoding = "UTF-8", warn = FALSE), collapse = "\n")
    ref_obj <- json_parse(ref_txt)
    lav_ref <- NULL
    if (!is.null(opts$lavaan_reference) && file.exists(opts$lavaan_reference)) {
      lav_txt <- paste(readLines(opts$lavaan_reference, encoding = "UTF-8", warn = FALSE), collapse = "\n")
      lav_ref <- json_parse(lav_txt)
    }
    res <- compare_results(current, ref_obj, lav_ref)
    write_json(res$report, opts$out)
    res$code
  }, error = function(e) {
    try(write_json(list(error = conditionMessage(e), exit_code = 2L), opts$out), silent = TRUE)
    2L
  })
  quit(save = "no", status = exit_code)
}

main()
