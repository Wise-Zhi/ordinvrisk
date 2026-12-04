# Deliberately small parser: object keys, numeric values, strings, arrays and objects.
.parse_json <- function(text) {
  pos <- 1L; size <- nchar(text)
  fail <- function() stop(paste("Unsupported or invalid parameter JSON at position", pos))
  skip <- function() {
    while (pos <= size && substr(text, pos, pos) %in% c(" ", "\t", "\r", "\n"))
      pos <<- pos + 1L
  }
  take <- function(token) {
    skip()
    if (substr(text, pos, pos) != token) fail()
    pos <<- pos + 1L
  }
  read_string <- function() {
    take('"')
    start <- pos
    while (pos <= size) {
      ch <- substr(text, pos, pos)
      if (ch == '"') {
        val <- substr(text, start, pos - 1L)
        pos <<- pos + 1L
        return(val)
      }
      if (ch == "\\" || ch %in% c("\n", "\r")) fail()
      pos <<- pos + 1L
    }
    fail()
  }
  value <- function() {
    skip()
    char <- substr(text, pos, pos)
    if (char == "{") {
      pos <<- pos + 1L; result <- list(); skip()
      if (substr(text, pos, pos) == "}") { pos <<- pos + 1L; return(result) }
      repeat {
        take('"'); start <- pos
        while (pos <= size && grepl("^[A-Za-z0-9_]$", substr(text, pos, pos)))
          pos <<- pos + 1L
        if (pos == start) fail()
        key <- substr(text, start, pos - 1L); take('"'); take(":")
        if (key %in% names(result)) fail()
        result[key] <- list(value()); skip()
        char <- substr(text, pos, pos); pos <<- pos + 1L
        if (char == "}") break
        if (char != ",") fail()
      }
      return(result)
    }
    if (char == "[") {
      pos <<- pos + 1L; result <- list(); skip()
      if (substr(text, pos, pos) == "]") { pos <<- pos + 1L; return(result) }
      repeat {
        result[length(result) + 1L] <- list(value()); skip()
        char <- substr(text, pos, pos); pos <<- pos + 1L
        if (char == "]") break
        if (char != ",") fail()
      }
      return(result)
    }
    if (char == '"') {
      return(read_string())
    }
    rest <- substr(text, pos, size)
    match <- regexpr("^-?(0|[1-9][0-9]*)(\\.[0-9]+)?([eE][+-]?[0-9]+)?", rest)
    if (match[1] != 1) fail()
    token <- regmatches(rest, match); pos <<- pos + nchar(token)
    number <- as.numeric(token)
    if (!is.finite(number)) fail()
    number
  }
  object <- value(); skip()
  if (pos <= size) fail()
  object
}

.validated_range_cache <- new.env(parent = emptyenv())
.validated_range <- function() {
  if (exists("bounds", envir = .validated_range_cache, inherits = FALSE))
    return(.validated_range_cache$bounds)
  path <- system.file("extdata", "validated_range.json", package = "ordinvrisk", mustWork = TRUE)
  text <- paste(readLines(path, encoding = "UTF-8", warn = FALSE), collapse = "\n")
  raw <- .parse_json(text)
  bounds <- list(
    tolerance = as.numeric(raw$tolerance),
    J = unlist(raw$J, use.names = FALSE),
    C = unlist(raw$C, use.names = FALSE),
    n_r = unlist(raw$n_r, use.names = FALSE),
    sample_size_ratio = unlist(raw$sample_size_ratio, use.names = FALSE),
    std_loading = unlist(raw$std_loading, use.names = FALSE),
    theta_ratio = unlist(raw$theta_ratio, use.names = FALSE),
    min_category_prob_min = as.numeric(raw$min_category_prob_min),
    preset_group_specific = list(
      loading_ratio = unlist(raw$preset_group_specific$loading_ratio, use.names = FALSE),
      standardized_threshold_difference_max =
        as.numeric(raw$preset_group_specific$standardized_threshold_difference_max)
    )
  )
  .validated_range_cache$bounds <- bounds
  bounds
}

read_params_json <- function(path) {
  text <- paste(readLines(path, encoding = "UTF-8", warn = FALSE), collapse = "\n")
  object <- .parse_json(text)
  if (!is.list(object) || is.null(names(object)))
    stop("Unsupported or invalid parameter JSON: top-level must be an object.")
  wrapped <- "params" %in% names(object)
  params <- if (wrapped) object$params else object
  if (!is.list(params) || is.null(names(params)))
    stop("Unsupported or invalid parameter JSON: params must be an object.")
  # Reject any string values except link == "probit" and distribution == "normal"
  for (key in names(params)) {
    val <- params[[key]]
    if (is.character(val)) {
      if (key == "link") {
        if (!identical(val, "probit")) stop("Only the probit link is supported.")
      } else if (key == "distribution") {
        if (!identical(val, "normal")) stop("Only a normal latent distribution is supported.")
      } else {
        stop(paste("Unsupported string value in parameter JSON for key:", key))
      }
    }
  }
  if (wrapped) {
    for (key in names(object)) {
      if (key != "params" && is.character(object[[key]]))
        stop(paste("Unsupported string value in parameter JSON for key:", key))
    }
  }
  for (key in c("lambda", "theta_r", "theta_f", "lambda_f")) {
    if (is.null(params[[key]])) next
    arr <- params[[key]]
    if (!is.list(arr) || !length(arr) ||
        !all(vapply(arr, function(x) is.numeric(x) && length(x) == 1, logical(1))))
      stop(paste("Unsupported or invalid array in parameter JSON for key:", key))
    params[[key]] <- unlist(arr, use.names = FALSE)
  }
  for (key in c("tau", intersect("tau_f", names(params)))) {
    tau <- params[[key]]
    invalid <- paste("Unsupported or invalid", key, "matrix in parameter JSON.")
    if (!is.list(tau) || !length(tau) || !all(vapply(tau, is.list, logical(1))))
      stop(invalid)
    widths <- lengths(tau)
    if (!all(widths == widths[1]) || widths[1] < 1 ||
        !all(vapply(unlist(tau, recursive = FALSE), function(x)
          is.numeric(x) && length(x) == 1, logical(1))))
      stop(invalid)
    params[[key]] <- matrix(unlist(tau, use.names = FALSE), nrow = length(tau), byrow = TRUE)
  }
  params <- validate_params(params)
  if (!wrapped) return(params)
  list(params = params, n_r = .sample_size(object$n_r, "n_r"),
       n_f = .sample_size(object$n_f, "n_f"))
}
