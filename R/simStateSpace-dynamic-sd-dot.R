#' Standard Deviations of the Dynamic States
#'
#' The standard deviations at the first occasion,
#' which standardize the pulse responses
#' ([SSMPulse()] and [SSMPseudoTrue()] with `std = TRUE`).
#'
#' @param x List with the elements `sigma0_l` and `dynamic`.
#'
#' @return Returns a numeric vector;
#'   stops when a standard deviation is zero.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .DynamicSD(x = list(sigma0_l = diag(2), dynamic = 1:2))
#'
#' @noRd
.DynamicSD <- function(x) {
  out <- sqrt(
    x = diag(x = tcrossprod(x = as.matrix(x = x$sigma0_l)))[x$dynamic]
  )
  if (!all(out > 0)) {
    stop(
      paste0(
        "`std = TRUE` needs dynamic states with positive variances",
        " at the first occasion."
      ),
      call. = FALSE
    )
  }
  out
}
