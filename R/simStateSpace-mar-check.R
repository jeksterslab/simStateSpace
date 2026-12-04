.CheckMAR <- function(mar, k, occasion) {
  # `mar` of `SimMissing()`: a list with `a` and `b`.
  Real <- function(x) {
    is.numeric(x = x) && all(is.finite(x = x))
  }
  stopifnot(
    "`mar` must be a list with the elements `a` and `b`." =
      is.list(x = mar) && all(c("a", "b") %in% names(x = mar)),
    "`mar$a` and `mar$b` must be numeric." = Real(mar$a) && Real(mar$b)
  )
  if (occasion) {
    stopifnot(
      "With `occasion = TRUE`, `mar$a` must be a number." =
        length(x = mar$a) == 1L,
      "With `occasion = TRUE`, `mar$b` must be a number or a `k` vector." =
        !is.matrix(x = mar$b) && length(x = mar$b) %in% c(1L, k)
    )
  } else {
    stopifnot(
      "`mar$a` must be a number or a vector of length `k`." =
        length(x = mar$a) %in% c(1L, k),
      "`mar$b` must be a number, a `k` vector, or a `k` by `k` matrix." =
        if (is.matrix(x = mar$b)) {
          identical(x = dim(x = mar$b), y = c(k, k))
        } else {
          length(x = mar$b) %in% c(1L, k)
        }
    )
  }
  invisible(x = TRUE)
}
