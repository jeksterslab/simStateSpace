#' Check a Numeric Matrix
#'
#' The matrix must be numeric and finite, with the dimensions given.
#'
#' @param x The argument.
#' @param name Character string. The name of the argument, for the message.
#' @param nrow,ncol Integers or `NULL`. The dimensions; `NULL` for any.
#' @param square Logical. If `TRUE`, the matrix must be square.
#' @param na Logical.
#'   If `TRUE`, elements may be missing or infinite (no bound).
#'
#' @return Returns `NULL` invisibly; stops at an invalid argument.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .CheckMatrix(x = diag(2), name = "beta", square = TRUE)
#'
#' @noRd
.CheckMatrix <- function(x,
                         name,
                         nrow = NULL,
                         ncol = NULL,
                         square = FALSE,
                         na = FALSE) {
  type <- is.numeric(x = x) || (na && is.logical(x = x))
  if (!is.matrix(x = x) || !type || length(x = x) == 0L) {
    stop("`", name, "` must be a numeric matrix.", call. = FALSE)
  }
  if (!na && !all(is.finite(x = x))) {
    stop("`", name, "` must contain only finite values.", call. = FALSE)
  }
  if (square && nrow(x = x) != ncol(x = x)) {
    stop("`", name, "` must be a square matrix.", call. = FALSE)
  }
  if (is.null(x = nrow)) {
    nrow <- dim(x = x)[1]
  }
  if (is.null(x = ncol)) {
    ncol <- dim(x = x)[2]
  }
  if (!all(dim(x = x) == c(nrow, ncol))) {
    stop(
      "`",
      name,
      "` must be a numeric ",
      nrow,
      " by ",
      ncol,
      " matrix.",
      call. = FALSE
    )
  }
  invisible(x = NULL)
}
