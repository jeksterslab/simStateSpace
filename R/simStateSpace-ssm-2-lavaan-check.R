#' Check the Arguments of `SSM2Lavaan()`
#'
#' @inheritParams SSM2Lavaan
#'
#' @return Returns `NULL` invisibly; stops at an invalid argument.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .CheckSSM2Lavaan(
#'   x = CLPM2SSM(mu = 1, beta = 0.5, psi_l = 1),
#'   time = 3,
#'   first = 0,
#'   psi_equal = TRUE
#' )
#'
#' @noRd
.CheckSSM2Lavaan <- function(x,
                             time,
                             first,
                             psi_equal) {
  Whole <- function(value, least) {
    is.numeric(x = value) && length(x = value) == 1L &&
      is.finite(x = value) && value >= least &&
      value == round(x = value)
  }
  stopifnot(
    "`x` must be the result of a translator." = inherits(
      x = x,
      what = "ssmmodel"
    ),
    "`time` must be an integer of at least 2." = Whole(
      value = time,
      least = 2
    ),
    "`first` must be a nonnegative integer." = Whole(
      value = first,
      least = 0
    ),
    "`psi_equal` must be `TRUE` or `FALSE`." = isTRUE(x = psi_equal) ||
      isFALSE(x = psi_equal)
  )
  if (x$model == "ctpanel") {
    stop(
      paste0(
        "The continuous-time panel model has no lavaan syntax;",
        " use `SSM2OpenMx()` or `SSM2Dynr()`."
      )
    )
  }
  invisible(x = NULL)
}
