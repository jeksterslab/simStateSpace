.CheckRealizedMoments <- function(x) {
  if (!is.list(x = x) || length(x = x) == 0) {
    stop(
      "`x` must be a non-empty list of numeric matrices."
    )
  }
  ok <- vapply(
    X = x,
    FUN = function(i) {
      is.matrix(x = i) && is.numeric(x = i)
    },
    FUN.VALUE = logical(length = 1)
  )
  if (!all(ok)) {
    stop(
      "Every element of `x` must be a numeric matrix."
    )
  }
  dims <- dim(x = x[[1]])
  same <- vapply(
    X = x,
    FUN = function(i) {
      identical(x = dim(x = i), y = dims)
    },
    FUN.VALUE = logical(length = 1)
  )
  if (!all(same)) {
    stop(
      "Every element of `x` must have the same dimensions."
    )
  }
  invisible(x = TRUE)
}
