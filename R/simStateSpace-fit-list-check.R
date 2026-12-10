#' Check a List of State Space Parameters
#'
#' @inheritParams .FitSpec
#'
#' @return Returns `TRUE` for a continuous-time model (`phi`),
#'   `FALSE` for a discrete-time model (`beta`).
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' \dontrun{
#' .CheckFitList(x = list(beta = 0.5), fixed = "lambda")
#' }
#'
#' @noRd
.CheckFitList <- function(x,
                          fixed) {
  stopifnot(
    "`x` must be a translator's result or a list." = is.list(x = x)
  )
  continuous <- is.null(x = x[["beta"]]) && !is.null(x = x[["phi"]])
  dynamics <- c("alpha", "beta", "psi_l")
  if (continuous) {
    dynamics <- c("iota", "phi", "sigma_l")
  }
  needed <- c("mu0", "sigma0_l", dynamics, "nu", "lambda", "theta_l")
  valid <- vapply(
    X = needed,
    FUN = function(i) {
      is.numeric(x = x[[i]]) && all(is.finite(x = x[[i]]))
    },
    FUN.VALUE = logical(length = 1)
  )
  if (!all(valid)) {
    stop(
      paste0(
        "`x` must have the numeric elements ",
        paste0("`", needed, "`", collapse = ", "),
        "; missing or not valid: ",
        paste0("`", needed[!valid], "`", collapse = ", "),
        "."
      )
    )
  }
  lambda <- as.matrix(x = x[["lambda"]])
  k <- nrow(x = lambda)
  p <- ncol(x = lambda)
  size <- c(p, p * p, p, p * p, p * p, k, k * p, k * k)
  if (!all(lengths(x = x[needed]) == size)) {
    stop("The dimensions of the elements of `x` do not agree.")
  }
  choices <- sub(pattern = "_l$", replacement = "", x = needed)
  if (!all(fixed %in% choices)) {
    stop(
      paste0(
        "`fixed` must be from ",
        paste0("\"", choices, "\"", collapse = ", "),
        "."
      )
    )
  }
  continuous
}
