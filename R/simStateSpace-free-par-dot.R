.FreePar <- function(par) {
  # The free parameters of a translator's arguments: every nonzero
  # element of a numeric argument (lower triangle only for `*_l`),
  # except `delta_t`; diagonals of `*_l` are bounded at 0.
  # Returns the starting values, lower bounds, and where each goes.
  start <- numeric(length = 0)
  lower <- numeric(length = 0)
  where <- list()
  for (name in names(x = par)) {
    value <- par[[name]]
    if (
      is.null(x = value) || !is.numeric(x = value) ||
        identical(x = name, y = "delta_t")
    ) {
      next
    }
    is_l <- grepl(pattern = "_l$", x = name)
    value <- as.matrix(x = value)
    free <- value != 0
    if (is_l) {
      free <- free & lower.tri(x = value, diag = TRUE)
    }
    idx <- which(x = free)
    if (length(x = idx) == 0) {
      next
    }
    bound <- rep(x = -Inf, times = length(x = idx))
    if (is_l) {
      bound[row(x = value)[idx] == col(x = value)[idx]] <- 0
    }
    start <- c(start, value[idx])
    lower <- c(lower, bound)
    where <- c(
      where,
      lapply(
        X = idx,
        FUN = function(i) {
          list(name = name, index = i)
        }
      )
    )
  }
  list(
    start = start,
    lower = lower,
    where = where
  )
}
