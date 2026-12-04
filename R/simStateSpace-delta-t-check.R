.CheckDeltaT <- function(delta_t, n, time) {
  # `delta_t` of the continuous-time simulators:
  # a positive number, a vector of `time - 1` positive intervals
  # (every person), or a list of `n` such vectors (person-specific).
  Positive <- function(x) {
    is.numeric(x = x) && all(is.finite(x = x)) && all(x > 0)
  }
  if (is.list(x = delta_t)) {
    ok <- length(x = delta_t) == n && all(
      vapply(
        X = delta_t,
        FUN = function(i) {
          Positive(i) && length(x = i) == time - 1
        },
        FUN.VALUE = logical(length = 1)
      )
    )
    if (!ok) {
      stop(
        "A list `delta_t` must have `n` elements, ",
        "each a vector of `time - 1` positive intervals.",
        call. = FALSE
      )
    }
  } else if (length(x = delta_t) == 1L) {
    stopifnot(
      "`delta_t` must be a positive number." = Positive(delta_t)
    )
  } else {
    stopifnot(
      "A vector `delta_t` must have `time - 1` positive intervals." =
        Positive(delta_t) && length(x = delta_t) == time - 1
    )
  }
  invisible(x = TRUE)
}
