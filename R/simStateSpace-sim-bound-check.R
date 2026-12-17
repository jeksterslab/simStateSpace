#' Check the Bounds of a Rejection Sampler
#'
#' Checks the arguments that `SimBetaN()`, `SimPhiN()`,
#' and their covariate versions share.
#'
#' @param lbound,ubound Matrices or `NULL`. The bounds.
#' @param name Character string. `"beta"` or `"phi"`.
#' @param p Integer. The number of rows of the matrix drawn.
#' @param bound Logical.
#' @param max_iter Positive integer.
#'
#' @return Returns `NULL` invisibly; stops at an invalid argument.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .CheckSimBound(
#'   lbound = NULL,
#'   ubound = NULL,
#'   name = "beta",
#'   p = 2,
#'   bound = FALSE,
#'   max_iter = 10
#' )
#'
#' @noRd
.CheckSimBound <- function(lbound,
                           ubound,
                           name,
                           p,
                           bound,
                           max_iter) {
  if (!is.null(x = lbound)) {
    .CheckMatrix(
      x = lbound,
      name = paste0(name, "_lbound"),
      nrow = p,
      ncol = p,
      na = TRUE
    )
  }
  if (!is.null(x = ubound)) {
    .CheckMatrix(
      x = ubound,
      name = paste0(name, "_ubound"),
      nrow = p,
      ncol = p,
      na = TRUE
    )
  }
  if (!isTRUE(x = bound) && !isFALSE(x = bound)) {
    stop("`bound` must be `TRUE` or `FALSE`.", call. = FALSE)
  }
  .CheckCount(x = max_iter, name = "max_iter")
  invisible(x = NULL)
}
