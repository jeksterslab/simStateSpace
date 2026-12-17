#' Check the Covariate of a Sampler
#'
#' Checks the covariate effects and values of `SimBetaNCovariate()`
#' and `SimPhiNCovariate()`.
#'
#' @param effect Matrix. The covariate effects.
#' @param name Character string. The name of `effect`, for the message.
#' @param x List. The covariate values.
#' @param n Integer. The number of replications.
#' @param p Integer. The number of rows of the matrix drawn.
#'
#' @return Returns `NULL` invisibly; stops at an invalid argument.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .CheckSimCovariate(diag(4), name = "beta1", x = list(1:4), n = 1, p = 2)
#'
#' @noRd
.CheckSimCovariate <- function(effect,
                               name,
                               x,
                               n,
                               p) {
  .CheckMatrix(x = effect, name = name, nrow = p * p)
  j <- ncol(x = effect)
  ok <- is.list(x = x) && length(x = x) >= n && all(
    vapply(
      X = x,
      FUN = function(i) {
        is.numeric(x = i) && length(x = i) == j && all(is.finite(x = i))
      },
      FUN.VALUE = logical(length = 1)
    )
  )
  if (!ok) {
    stop(
      "`x` must be a list of `n` numeric vectors of length ",
      j,
      " (the columns of `",
      name,
      "`).",
      call. = FALSE
    )
  }
  invisible(x = NULL)
}
