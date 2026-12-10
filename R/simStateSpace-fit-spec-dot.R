#' State Space Matrices with Labels
#'
#' The matrices that `SSM2OpenMx()` and `SSM2Dynr()` write,
#' each with the values and the labels of its free elements.
#'
#' @param x Result of a translator, or a list of the arguments of
#'   [SimSSMFixed()] or [SimSSMLinSDEFixed()].
#' @param fixed Character vector.
#'   For a list, the matrices held at their values.
#'
#' @return Returns a list with `mu0`, `sigma0`, `alpha`, `beta`,
#'   `beta_add` (added to `beta`; `NULL` for most models),
#'   `psi`, `nu`, `lambda`, `theta` (results of `.FitPar()`),
#'   `states`, `observed`, and `continuous`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .FitSpec(x = CLPM2SSM(mu = 1, beta = 0.5, psi_l = 1))
#'
#' @noRd
.FitSpec <- function(x,
                     fixed = "lambda") {
  if (inherits(x = x, what = "ssmmodel")) {
    out <- .FitSpecModel(x = x)
  } else {
    out <- .FitSpecList(x = x, fixed = fixed)
  }
  out$observed <- paste0(
    "y",
    seq_len(length.out = nrow(x = out$lambda$values))
  )
  out
}
