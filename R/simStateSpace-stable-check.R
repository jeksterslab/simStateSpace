#' Check that a System Is Stable
#'
#' The steady-state moments exist only for a stable system:
#' in discrete time, the spectral radius of the transition matrix
#' is less than 1;
#' in continuous time, the spectral abscissa of the drift matrix
#' is less than 0.
#'
#' @param x Numeric square matrix.
#'   The transition matrix or the drift matrix.
#' @param name Character string. The name of the argument, for the message.
#' @param continuous Logical. If `TRUE`, `x` is a drift matrix.
#'
#' @return Returns `NULL` invisibly; stops when the system is not stable.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .CheckStable(x = diag(0.5, 2), name = "beta", continuous = FALSE)
#'
#' @noRd
.CheckStable <- function(x,
                         name,
                         continuous) {
  if (continuous) {
    ok <- SpectralAbscissa(x = x) < 0
    rule <- "its spectral abscissa must be less than 0"
  } else {
    ok <- SpectralRadius(x = x) < 1
    rule <- "its spectral radius must be less than 1"
  }
  if (!isTRUE(x = ok)) {
    stop(
      paste0(
        "`",
        name,
        "` is not stable, so the system has no steady state: ",
        rule,
        "."
      ),
      call. = FALSE
    )
  }
  invisible(x = NULL)
}
