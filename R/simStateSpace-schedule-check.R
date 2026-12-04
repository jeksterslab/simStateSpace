.CheckSchedule <- function(n, time = 2) {
  # `n` and `time` of the `Schedule*()` functions.
  Count <- function(x, min) {
    is.numeric(x = x) && length(x = x) == 1L && is.finite(x = x) &&
      x >= min && x == round(x = x)
  }
  stopifnot(
    "`n` must be a positive integer." = Count(n, 1),
    "`time` must be an integer of at least 2." = Count(time, 2)
  )
  invisible(x = TRUE)
}
