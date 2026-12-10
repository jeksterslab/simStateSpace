#' State Space Matrices with Labels from a List
#'
#' Every nonzero element is free, except in the matrices in `fixed`.
#'
#' @inheritParams .FitSpec
#'
#' @return See `.FitSpec()`, without `observed`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .FitSpecList(
#'   x = list(
#'     mu0 = 0, sigma0_l = 1, alpha = 0, beta = 0.5, psi_l = 1,
#'     nu = 0, lambda = 1, theta_l = 0.5
#'   ),
#'   fixed = "lambda"
#' )
#'
#' @noRd
.FitSpecList <- function(x,
                         fixed) {
  continuous <- .CheckFitList(x = x, fixed = fixed)
  # our names, and the names of the arguments
  args <- c(
    mu0 = "mu0",
    sigma0 = "sigma0_l",
    alpha = "alpha",
    beta = "beta",
    psi = "psi_l",
    nu = "nu",
    lambda = "lambda",
    theta = "theta_l"
  )
  if (continuous) {
    args[c("alpha", "beta", "psi")] <- c("iota", "phi", "sigma_l")
  }
  out <- lapply(
    X = args,
    FUN = function(i) {
      value <- x[[i]]
      name <- sub(pattern = "_l$", replacement = "", x = i)
      cov <- name != i
      if (cov) {
        value <- tcrossprod(x = as.matrix(x = value))
      } else if (i %in% c("beta", "phi", "lambda")) {
        value <- as.matrix(x = value)
      } else {
        value <- as.vector(x = value)
      }
      .FitPar(
        values = value,
        name = name,
        free = value != 0 & !(name %in% fixed),
        cov = cov
      )
    }
  )
  out$states <- paste0(
    "eta_",
    seq_len(length.out = ncol(x = out$lambda$values))
  )
  out$continuous <- continuous
  out
}
