args <- commandArgs(trailingOnly = TRUE)
reproduction <- args[[1]]
out <- args[[2]]
smoke <- args[[3]] == "smoke"
models_dir <- args[[4]]
library(lavaan)
stopifnot(getRversion() == "4.6.2", packageVersion("lavaan") == "0.7.3")
cat("R ", R.version.string, "\nR.home ", R.home(), "\nlavaan ", as.character(packageVersion("lavaan")),
    " ", find.package("lavaan"), "\n", sep = "")
items <- paste0("A", 1:5)
n_expected <- c(896L, 1813L)
raw <- read.csv(file.path(reproduction, "data/bfi.csv"), row.names = 1L)
dictionary <- read.csv(file.path(reproduction, "data/bfi_dictionary.csv"), row.names = 1L)
keys <- setNames(dictionary$Keying, rownames(dictionary))
data <- raw[, c("gender", items)]
data <- data[complete.cases(data), , drop = FALSE]
for (item in items) if (keys[[item]] == -1) data[[item]] <- 7L - data[[item]]
levels_used <- lapply(split(data[items], data$gender), function(rows) lapply(rows, function(x) sort(unique(x))))
stopifnot(identical(as.integer(sort(unique(data$gender))), c(1L, 2L)),
          identical(as.integer(table(data$gender)), n_expected),
          all(complete.cases(data)),
          all(vapply(unlist(levels_used, recursive = FALSE),
                     function(x) identical(as.integer(x), 1:6), logical(1))))
print(table(data$gender))
print(levels_used)
syntax_for <- function(id) {
    gsub("ITEM", "A", paste(readLines(file.path(models_dir, paste0(id, ".lav")),
                                     encoding = "UTF-8"), collapse = "\n"), fixed = TRUE)
}
# Fit with an option to represent equality constraints explicitly.
fit_one <- function(syntax, data, ceq.simple = TRUE) {
    cfa(syntax, data = data, group = "gender", group.label = c("1", "2"),
        ordered = TRUE, estimator = "WLSMV", parameterization = "theta",
        auto.fix.first = FALSE, ceq.simple = ceq.simple)
}
stats <- function(fit) fitMeasures(fit, c("chisq.scaled", "df.scaled"))
measures <- c("chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.robust", "tli.robust",
              "rmsea.robust", "rmsea.ci.lower.robust", "rmsea.ci.upper.robust", "srmr")
save_table <- function(data, name) write.csv(data, file.path(out, paste0(name, ".csv")), row.names = FALSE)

m3_syntax <- syntax_for("M3")
m3 <- fit_one(m3_syntax, data)
m3_stats <- stats(m3)
print(m3_stats, digits = 16)
ref <- 167.471218962702
tol <- 4e-06
stopifnot(abs(m3_stats[["chisq.scaled"]] - ref) <= tol * abs(ref),
          m3_stats[["df.scaled"]] == 34)
stopifnot(identical(as.integer(lavInspect(m3, "nobs")), n_expected),
          identical(lavInspect(m3, "group.label"), c("1", "2")))

check_fit <- function(fit) {
    if (!lavInspect(fit, "converged")) return("nonconvergence")
    if (!isTRUE(lavInspect(fit, "post.check"))) return("post.check")
    pt <- parTable(fit)
    variances <- pt$est[pt$op == "~~" & pt$lhs == pt$rhs]
    if (any(!is.finite(variances) | variances <= 0)) return("nonpositive or nonfinite variance")
    ""
}

score_rows <- function(fit, anchors) {
    pt <- parTable(fit)
    param <- pt[pt$group %in% 1:2 & pt$label != "" & pt$op %in% c("=~", "|"), ]
    param$item <- ifelse(param$op == "=~", param$rhs, param$lhs)
    expected <- param[param$group == 1L & param$item %in% anchors, ]
    result <- tryCatch(lavTestScore(fit, univariate = TRUE, information = "expected"),
                       error = function(e) {
                           if (grepl("no equality constraints found", conditionMessage(e), fixed = TRUE)) return(NULL)
                           stop(e)
                       })
    tab <- result$uni
    if (is.null(tab) || !all(c("lhs", "rhs") %in% names(tab))) return(list(listed = FALSE, table = tab))
    left <- match(tab$lhs, param$plabel)
    right <- match(tab$rhs, param$plabel)
    label <- param$label[left]
    valid <- !is.na(left) & !is.na(right) & label == param$label[right] & param$group[left] != param$group[right]
    tab$item <- param$item[left]
    tab$parameter <- label
    listed <- length(expected$label) == 6L * length(anchors) &&
        all(valid) && identical(sort(label), sort(expected$label))
    list(listed = listed, table = tab)
}

syntax_release <- function(syntax, item) {
    j <- substring(item, 2)
    syntax <- gsub(paste0("c(l", j, ",l", j, ")"), "c(NA,NA)", syntax, fixed = TRUE)
    for (k in 1:5) {
        label <- paste0("th", j, "_", k)
        syntax <- gsub(paste0("c(", label, ",", label, ")"), "c(NA,NA)", syntax, fixed = TRUE)
    }
    gsub(paste0(item, " ~~ c(1,NA)*", item), paste0(item, " ~~ c(1,1)*", item), syntax, fixed = TRUE)
}

select_model <- function() {
    current <- m3
    syntax <- m3_syntax
    released <- character()
    history <- data.frame(round = integer(), item = character(), parameter = character(),
                          lhs = character(), rhs = character(), status = character())
    status <- ""
    for (round in 1:2) {
        anchors <- setdiff(items, released)
        score <- score_rows(current, anchors)
        if (!score$listed) {
            if (!is.null(score$table)) save_table(score$table, paste0("score_initial_", round))
            explicit <- fit_one(syntax, data, ceq.simple = FALSE)
            original <- stats(current)
            fallback <- stats(explicit)
            save_table(rbind(original, fallback), paste0("score_fallback_", round))
            stopifnot(abs(original[[1]] - fallback[[1]]) <= 1e-6, original[[2]] == fallback[[2]])
            score <- score_rows(explicit, anchors)
            if (!score$listed) {
                if (!is.null(score$table)) save_table(score$table, paste0("score_unmapped_", round))
                stop("Explicit score table does not identify all expected cross-group constraints")
            }
        }
        tab <- score$table
        for (column in c("X2.scaled", "p.value.scaled")) {
            if (!column %in% names(tab)) tab[[column]] <- NA_real_
        }
        save_table(tab, paste0("score_", round))
        if (any(!is.finite(tab$X2.scaled) | !is.finite(tab$p.value.scaled))) {
            status <- "missing scaled score statistic"
            current <- NULL
            break
        }
        eligible <- tab[tab$p.value.scaled < .001, ]
        if (nrow(eligible) == 0) {
            status <- if (round == 1L) "no release needed" else "no remaining p < .001"
            break
        }
        candidate <- eligible[order(-eligible$X2.scaled, match(eligible$item, items)), ][1, ]
        proposed_syntax <- syntax_release(syntax, candidate$item)
        writeLines(proposed_syntax, file.path(out, paste0("release_", round, ".lav")), useBytes = TRUE)
        proposed <- fit_one(proposed_syntax, data)
        invalid <- check_fit(proposed)
        decision <- if (invalid == "") "released" else invalid
        history <- rbind(history, data.frame(round, candidate[c("item", "parameter", "lhs", "rhs")],
                                             status = decision))
        if (invalid != "") {
            status <- paste("refit failed:", invalid)
            if (round == 1L) {
                current <- NULL
                status <- paste("unidentified;", status)
            }
            break
        }
        syntax <- proposed_syntax
        current <- proposed
        released <- c(released, candidate$item)
        if (length(released) == 2L) status <- "two-item limit"
    }
    save_table(history, "decisions")
    save_table(data.frame(status, released = paste(released, collapse = ",")), "selection")
    list(fit = current, syntax = syntax, released = released)
}

# Thresholds are raw cut points. All item intercepts are fixed to zero.
# lavInspect(fit, "delta") returns a derivative matrix in lavaan 0.7-3.
# The fitted item scale factors are the delta coefficient matrices.
check_mapping <- function(fit, model, anchor = NULL) {
    pt <- parTable(fit)
    get <- function(g, op, lhs, rhs) {
        est <- pt$est[pt$group == g & pt$op == op & pt$lhs == lhs & pt$rhs == rhs]
        stopifnot(length(est) == 1L, is.finite(est))
        est
    }
    implied <- lavInspect(fit, "implied")
    coefficients <- lavInspect(fit, "coef")
    if (model == "Aw") {
        direct <- lavInspect(fit, "delta")
        print(lapply(direct, dim))
    }
    for (g in 1:2) {
        lam <- vapply(items, function(item) get(g, "=~", "eta", item), numeric(1))
        nu <- vapply(items, function(item) get(g, "~1", item, ""), numeric(1))
        theta <- vapply(items, function(item) get(g, "~~", item, item), numeric(1))
        psi <- get(g, "~~", "eta", "eta")
        alpha <- get(g, "~1", "eta", "")
        tau <- t(vapply(items, function(item) vapply(paste0("t", 1:5),
                          function(k) get(g, "|", item, k), numeric(1)), numeric(5)))
        stopifnot(all(nu == 0), all(theta > 0), psi > 0)
        prefix <- paste(model, g, sep = "_")
        save_table(data.frame(item = items, lambda = lam, theta = theta, intercept = nu,
                              psi, alpha, setNames(as.data.frame(tau), paste0("tau", 1:5))), paste0(prefix, "_parameters"))
        if (model == "Bpsi") next
        keys <- as.vector(t(outer(items, paste0("t", 1:5), paste, sep = "|")))
        stopifnot(setequal(keys, names(implied[[g]]$th)),
                  setequal(items, rownames(implied[[g]]$cov)))
        implied_cov <- implied[[g]]$cov[items, items]
        implied_th <- implied[[g]]$th[keys]
        reported_delta <- as.numeric(coefficients[[g]]$delta[items, 1])
        compare <- function(theta, label, item = "") {
            raw_cov <- tcrossprod(lam) * psi + diag(theta)
            scale <- 1 / sqrt(diag(raw_cov))
            cov <- raw_cov * tcrossprod(scale)
            th <- as.vector(t((tau - lam * alpha) * scale))
            save_table(data.frame(row_item = rep(items, times = 5), column_item = rep(items, each = 5),
                                  mapped = as.vector(cov), lavaan = as.vector(implied_cov)), paste0(label, "_cov"))
            save_table(data.frame(threshold = keys, mapped = th, lavaan = as.numeric(implied_th)), paste0(label, "_th"))
            save_table(data.frame(item = items, mapped = scale, lavaan = reported_delta), paste0(label, "_delta"))
            maxima <- c(max(abs(cov - implied_cov)), max(abs(th - implied_th)), max(abs(scale - reported_delta)))
            data.frame(model, group = g, item, alpha, psi, cov_max = maxima[1],
                       th_max = maxima[2], delta_max = maxima[3], matches = all(maxima <= 1e-6))
        }
        save_table(compare(theta, prefix), paste0(prefix, "_mapping"))
        if (g == 2 && !is.null(anchor)) {
            theta[match(anchor, items)] <- 1.1 * theta[match(anchor, items)]
            label <- paste0(prefix, "_negative")
            save_table(compare(theta, label, anchor), paste0(label, "_mapping"))
        }
    }
}

main <- function() {
    selected <- select_model()
    b <- selected$fit
    m0 <- fit_one(syntax_for("M0"), data)
    fits <- list(M0 = m0, M3 = m3)
    if (!is.null(b)) fits$B <- b
    if (!is.null(b)) {
        syntax <- sub("eta ~~ c(1,1)*eta", "eta ~~ c(1,NA)*eta", selected$syntax, fixed = TRUE)
        stopifnot(!identical(syntax, selected$syntax))
        fit <- fit_one(syntax, data)
        outcome <- check_fit(fit)
        save_table(data.frame(outcome), "Bpsi_status")
        if (outcome == "") fits$Bpsi <- fit
    }
    fit_summary <- do.call(rbind, lapply(names(fits), function(model) {
        fit <- fits[[model]]
        nm <- as.integer(lavInspect(fit, "nobs"))
        data.frame(model, n_r = nm[1], n_f = nm[2], fit_check = check_fit(fit),
                   as.list(fitMeasures(fit, measures)), check.names = FALSE)
    }))
    save_table(fit_summary, "fit_summary")
    lrt_sets <- fit_summary[fit_summary$model %in% c("M0", "M3", "B"), ]
    if (!is.null(b) && all(lrt_sets$n_r == n_expected[1]) && all(lrt_sets$n_f == n_expected[2])) {
        for (model in c("M0", "M3")) {
            lrt <- tryCatch(lavTestLRT(fits[[model]], b), error = identity)
            if (inherits(lrt, "error")) {
                save_table(data.frame(error = conditionMessage(lrt)), paste0("lrt_", model))
            } else {
                save_table(data.frame(model = rownames(lrt), as.data.frame(lrt), check.names = FALSE),
                           paste0("lrt_", model))
            }
        }
    }

    if (smoke) {
        swapped <- data
        swapped$gender <- 3L - swapped$gender
        swapped_fit <- fit_one(m3_syntax, swapped)
        chi <- stats(m3)[[1]]
        chi_swapped <- stats(swapped_fit)[[1]]
        alpha <- lavInspect(m3, "mean.lv")[[2]][["eta"]]
        alpha_swapped <- lavInspect(swapped_fit, "mean.lv")[[2]][["eta"]]
        passed <- abs(chi - chi_swapped) > 1e-6 || alpha * alpha_swapped < 0
        save_table(data.frame(chi, chi_swapped, alpha, alpha_swapped, passed), "negative_swapped_labels")
        stopifnot(passed)
    }

    check_mapping(m3, "Aw")
    if (!is.null(b)) check_mapping(b, "B", setdiff(items, selected$released)[[1]])
    if (!is.null(fits$Bpsi)) check_mapping(fits$Bpsi, "Bpsi")
    paths <- list.files(out, pattern = "_mapping\\.csv$", full.names = TRUE)
    gates <- lapply(paths, read.csv)
    expected <- !grepl("_negative_mapping\\.csv$", basename(paths))
    passed <- all(vapply(gates, function(g) isTRUE(g$matches), logical(1)) == expected)
    save_table(data.frame(mapping_passed = passed, B_available = !is.null(b)), "gate")
}
main()
save_table(as.data.frame(as.list(proc.time())), "R_timing")
