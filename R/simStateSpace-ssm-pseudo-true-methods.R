#' Print Method for an Object of Class `ssmpseudotrue`
#'
#' @param x Object of class `ssmpseudotrue` ([SSMPseudoTrue()]).
#' @param digits Integer indicating the number of decimal places to display.
#' @param ... further arguments.
#' @return Returns `x` invisibly.
#'
#' @examples
#' x <- STARTS2SSM(
#'   mu = 0,
#'   sigma_trait_l = sqrt(0.5),
#'   beta = 0.6,
#'   psi_l = sqrt(0.32),
#'   theta_l = sqrt(0.3)
#' )
#' fit <- CLPM2SSM(mu = 0.1, beta = 0.5, psi_l = 1)
#' print(SSMPseudoTrue(x = x, fit = fit, time = 4))
#'
#' @family Population Value Functions
#' @keywords methods
#' @export
print.ssmpseudotrue <- function(x,
                                digits = 4,
                                ...) {
  cat("\nPseudo-true values of the model:", x$fit$model, "\n")
  cat(
    "\nDiscrepancy:",
    round(x = x$discrepancy, digits = digits),
    " Free parameters:",
    x$npar,
    " df:",
    x$df,
    " RMSEA:",
    round(x = x$rmsea, digits = digits),
    " Converged:",
    x$converged,
    "\n"
  )
  cat("\nPulse responses (generating `tau`, fitted `theta_star`):\n")
  pulse <- x$pulse
  numeric_cols <- c("tau", "theta_star", "mismatch")
  pulse[numeric_cols] <- round(x = pulse[numeric_cols], digits = digits)
  print(x = pulse, row.names = FALSE)
  print(x = x$fit, digits = digits)
  invisible(x = x)
}
