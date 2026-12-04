.Irregular <- function(delta_t) {
  # `TRUE` when `delta_t` holds intervals (a vector or a list)
  # rather than one interval.
  is.list(x = delta_t) || length(x = delta_t) > 1L
}
