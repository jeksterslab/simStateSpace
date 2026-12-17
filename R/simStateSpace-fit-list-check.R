#' Check a List of State Space Parameters
#'
#' The elements must be numeric, with the shapes of the arguments of
#' [SimSSMFixed()] or [SimSSMLinSDEFixed()].
#' Covariates stop: the code has no covariate effects.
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
  # a matrix of the right length can have the wrong shape
  square <- c("sigma0_l", dynamics[-1], "theta_l")
  ok <- vapply(
    X = square,
    FUN = function(i) {
      d <- dim(x = x[[i]])
      length(x = x[[i]]) == 1L ||
        (length(x = d) == 2L && d[1] == d[2])
    },
    FUN.VALUE = logical(length = 1)
  )
  if (!all(ok)) {
    stop(
      paste0(
        "Not a square matrix in `x`: ",
        paste0("`", square[!ok], "`", collapse = ", "),
        "."
      )
    )
  }
  covariates <- !is.null(x = x[["gamma"]]) || !is.null(x = x[["kappa"]])
  if (!is.null(x = x[["type"]])) {
    covariates <- x[["type"]] > 0
  }
  if (covariates) {
    stop(
      paste0(
        "`x` has covariates (`gamma`, `kappa`, or `type` above 0),",
        " which the code cannot fit."
      )
    )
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
