args <- commandArgs(trailingOnly = TRUE)
repro <- args[1]
out <- args[2]
models_dir <- args[3]
scales <- strsplit(args[4], "", fixed = TRUE)[[1]]
library(lavaan)
stopifnot(getRversion() == args[5], packageVersion("lavaan") == args[6])
cat("R", as.character(getRversion()), "lavaan", as.character(packageVersion("lavaan")), find.package("lavaan"), "\n")
fit_one <- function(syntax, data) {
  cfa(syntax, data = data, group = "gender", group.label = c("1", "2"),
      ordered = TRUE, estimator = "WLSMV", parameterization = "theta",
      auto.fix.first = FALSE, ceq.simple = TRUE)
}

raw <- read.csv(file.path(repro, "data/bfi.csv"), row.names = 1L)
dictionary <- read.csv(file.path(repro, "data/bfi_dictionary.csv"), row.names = 1L)
keys <- setNames(dictionary$Keying, rownames(dictionary))
measures <- c("npar", "df", "chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.robust", "tli.robust",
              "rmsea.robust", "rmsea.ci.lower.robust", "rmsea.ci.upper.robust", "cfi.scaled", "tli.scaled",
              "rmsea.scaled", "rmsea.ci.lower.scaled", "rmsea.ci.upper.scaled", "srmr")
models <- comparisons <- list()
expected <- data.frame(npar = c(60, 41, 37, 36, 31, 32), df = c(10, 29, 33, 34, 39, 38))
pairs <- rbind(c(1L, 2L), c(2L, 3L), c(3L, 4L), c(4L, 5L), c(3L, 6L))

for (scale in scales) {
  items <- paste0(scale, seq_len(5))
  data <- raw[, c("gender", items)]
  data <- data[complete.cases(data), , drop = FALSE]
  for (item in items) if (keys[[item]] == -1) data[[item]] <- 7L - data[[item]]
  categories <- sapply(items, function(item)
    table(factor(data$gender, levels = 1:2), factor(data[[item]], levels = 1:6)))
  fits <- stats <- vector("list", 6)
  for (id in seq_len(6)) {
    name <- paste0("M", id - 1L)
    syntax <- gsub("ITEM", scale, readLines(file.path(models_dir, paste0(name, ".lav")), warn = FALSE), fixed = TRUE)
    row <- c(list(scale = scale, model = name, converged = NA, post_check = NA, valid = NA,
                  status = "", warning = "", error = ""),
             as.list(setNames(rep(NA_real_, length(measures)), measures)))
    warnings <- character()
    if (any(categories == 0L)) {
      row$status <- "empty_categories"
    } else {
      fit <- tryCatch(withCallingHandlers(fit_one(syntax, data), warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = identity)
      if (inherits(fit, "error")) {
        row$status <- "error"
        row$error <- conditionMessage(fit)
      } else {
        fits[[id]] <- fit
        row$converged <- lavInspect(fit, "converged")
        row$npar <- lavInspect(fit, "npar")
        if (row$converged) {
          row$post_check <- suppressWarnings(lavInspect(fit, "post.check"))
          fm <- fitMeasures(fit, measures)
          row[names(fm)] <- as.list(fm)
        } else {
          test <- methods::slot(fit, "test")
          if (length(test) && length(test[[1]]$df)) row$df <- test[[1]]$df
        }
        row$valid <- isTRUE(row$npar == expected$npar[id] && row$df == expected$df[id])
        row$status <- if (row$converged) "converged" else "not_converged"
      }
    }
    row$warning <- paste(warnings, collapse = " | ")
    stats[[id]] <- row
    models[[length(models) + 1L]] <- as.data.frame(row)
  }
  for (i in seq_len(nrow(pairs))) {
    a <- pairs[i, 1]
    b <- pairs[i, 2]
    x <- stats[[a]]
    y <- stats[[b]]
    row <- list(scale = scale, from = x$model, to = y$model, status = "", post_check = NA,
                chisq_diff = NA, df_diff = NA, p = NA, cfi_diff = NA, cfi_basis = "",
                rmsea_diff = NA, rmsea_basis = "", warning = "", error = "")
    if (isFALSE(x$valid) || isFALSE(y$valid)) {
      row$status <- "invalid_dimensions"
    } else if (!isTRUE(x$converged) || !isTRUE(y$converged)) {
      row$status <- "unavailable"
    } else {
      row$post_check <- x$post_check && y$post_check
      warnings <- character()
      lrt <- tryCatch(withCallingHandlers(lavTestLRT(fits[[a]], fits[[b]]), warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = identity)
      row$warning <- paste(warnings, collapse = " | ")
      if (inherits(lrt, "error")) {
        row$status <- "error"
        row$error <- conditionMessage(lrt)
      } else {
        row$chisq_diff <- lrt[2, "Chisq diff"]
        row$df_diff <- lrt[2, "Df diff"]
        row$p <- lrt[2, "Pr(>Chisq)"]
        row$status <- if (isTRUE(row$df_diff == c(19, 4, 1, 5, 5)[i])) "computed" else "invalid_lrt_df"
      }
      for (metric in c("cfi", "rmsea")) {
        k <- paste0(metric, ".robust")
        basis <- if (all(is.finite(c(x[[k]], y[[k]])))) "robust" else "scaled"
        k <- paste0(metric, ".", basis)
        row[[paste0(metric, "_diff")]] <- y[[k]] - x[[k]]
        row[[paste0(metric, "_basis")]] <- basis
      }
    }
    comparisons[[length(comparisons) + 1L]] <- as.data.frame(row)
  }
}
write.csv(do.call(rbind, models), file.path(out, "lavaan_models.csv"), row.names = FALSE)
write.csv(do.call(rbind, comparisons), file.path(out, "lavaan_lrt.csv"), row.names = FALSE)
