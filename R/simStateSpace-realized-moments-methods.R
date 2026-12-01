#' Print Method for an Object of Class `realizedmoments`
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param x Object of class `realizedmoments`,
#'   the output of [RealizedMoments()].
#' @param digits Integer.
#'   Number of digits to print.
#' @param ... Additional arguments.
#'
#' @return Prints the realized means,
#'   their Monte Carlo standard errors,
#'   and the rejection or projection rate,
#'   and returns `x` invisibly.
#'
#' @examples
#' set.seed(42)
#' beta <- matrix(
#'   data = c(0.7, 0.0, 0.0, 0.6),
#'   nrow = 2
#' )
#' vcov_beta_vec_l <- t(chol(0.04 * diag(4)))
#' x <- SimBetaN(
#'   n = 100,
#'   beta = beta,
#'   vcov_beta_vec_l = vcov_beta_vec_l
#' )
#' print(RealizedMoments(x = x))
#'
#' @keywords methods
#' @export
print.realizedmoments <- function(x,
                                  digits = 4,
                                  ...) {
  cat("Realized moments of", x$n, "matrices\n\n")
  cat("Mean:\n")
  base::print(x = round(x = x$mean, digits = digits))
  cat("\nMonte Carlo standard error of the mean:\n")
  base::print(x = round(x = x$se_mean, digits = digits))
  cat("\nVariances of the elements (column-major order):\n")
  base::print(x = round(x = diag(x = x$vcov), digits = digits))
  if (!is.na(x = x$rejection_rate)) {
    cat(
      "\nDraws:",
      x$draws,
      "\nRejection rate:",
      round(x = x$rejection_rate, digits = digits),
      "\n"
    )
  }
  if (!is.na(x = x$projection_rate)) {
    cat(
      "\nProjection rate:",
      round(x = x$projection_rate, digits = digits),
      "\n"
    )
  }
  invisible(x = x)
}
