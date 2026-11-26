# Deliberately small parser: object keys, numeric values, arrays and objects.
read_params_json <- function(path) {
  text <- paste(readLines(path, encoding = "UTF-8", warn = FALSE), collapse = "\n")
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
    rest <- substr(text, pos, size)
    match <- regexpr("^-?(0|[1-9][0-9]*)(\\.[0-9]+)?([eE][+-]?[0-9]+)?", rest)
    if (match[1] != 1) fail()
    token <- regmatches(rest, match); pos <<- pos + nchar(token)
    number <- as.numeric(token)
    if (!is.finite(number)) fail()
    number
  }
  object <- value(); skip()
  if (pos <= size || is.null(names(object))) fail()
  wrapped <- "params" %in% names(object)
  params <- if (wrapped) object$params else object
  if (!is.list(params) || is.null(names(params))) fail()
  for (key in c("lambda", "theta_r", "theta_f")) {
    if (is.null(params[[key]])) next
    arr <- params[[key]]
    if (!is.list(arr) || !length(arr) ||
        !all(vapply(arr, function(x) is.numeric(x) && length(x) == 1, logical(1)))) fail()
    params[[key]] <- unlist(arr, use.names = FALSE)
  }
  tau <- params$tau
  if (!is.list(tau) || !length(tau) || !all(vapply(tau, is.list, logical(1)))) fail()
  widths <- lengths(tau)
  if (!all(widths == widths[1]) || widths[1] < 1 ||
      !all(vapply(unlist(tau, recursive = FALSE), function(x)
        is.numeric(x) && length(x) == 1, logical(1)))) fail()
  params$tau <- matrix(unlist(tau, use.names = FALSE), nrow = length(tau), byrow = TRUE)
  params <- validate_params(params)
  if (!wrapped) return(params)
  list(params = params, n_r = .sample_size(object$n_r, "n_r"),
       n_f = .sample_size(object$n_f, "n_f"))
}
