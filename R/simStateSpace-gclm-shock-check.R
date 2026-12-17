#' Check the First Shock of a General Cross-Lagged Model
#'
#' The code that fits the model gives the shock at the first occasion
#' the covariance matrix `psi`, as every other shock,
#' and the within-person components contain it.
#' So the initial covariance matrix must have `psi`
#' as the covariance matrix of the shocks
#' and as their covariance matrix with the within-person components.
#' The stationary covariance matrix (the default) does.
#'
#' @param x Result of [GCLM2SSM()].
#' @param sigma0 Numeric matrix.
#'   The covariance matrix of the states at the first occasion.
#'
#' @return Returns `NULL` invisibly;
#'   stops when the first shock does not have the covariance matrix `psi`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' x <- GCLM2SSM(
#'   mu = 0, sigma_trait_l = 1, beta = 0.5, m = 0.2, psi_l = 1
#' )
#' .CheckGCLMShock(x = x, sigma0 = tcrossprod(x$sigma0_l))
#'
#' @noRd
.CheckGCLMShock <- function(x,
                            sigma0) {
  shock <- grep(pattern = "^shock_", x = x$states)
  psi <- tcrossprod(x = as.matrix(x = x$par$psi_l))
  tol <- 1e-6 * max(diag(x = sigma0))
  ok <- all(abs(x = sigma0[shock, shock] - psi) <= tol) &&
    all(abs(x = sigma0[x$dynamic, shock] - psi) <= tol)
  if (!ok) {
    stop(
      paste0(
        "The code gives the first shock the covariance matrix `psi`,",
        " but `sigma0_dyn_l` gives it another one."
      ),
      call. = FALSE
    )
  }
  invisible(x = NULL)
}
