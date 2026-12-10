#' The General Cross-Lagged Model for dynr
#'
#' dynr transforms a covariance matrix back once per use,
#' so a `psi` shared by the process noise and the initial condition
#' is reported wrong.
#' Here the shocks have fixed unit variances in both places,
#' and the Cholesky factor `psi_l` is in the loadings
#' and in the dynamic equations, which gives the same model.
#'
#' @param spec Result of `.FitSpec()`.
#' @param x Result of [GCLM2SSM()].
#'
#' @return Returns `spec` with the new matrices, and with `formulas`
#'   (the dynamic equations) and `psi_l` (result of `.FitPar()`).
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' x <- GCLM2SSM(
#'   mu = 1, sigma_trait_l = 1, beta = 0.5, m = 0.2, psi_l = 1
#' )
#' .DynrGCLM(spec = .FitSpec(x = x), x = x)$formulas
#'
#' @noRd
.DynrGCLM <- function(spec,
                      x) {
  k <- nrow(x = x$lambda)
  vars <- seq_len(length.out = k)
  pred <- x$dynamic
  shock <- pred + k
  psi_l <- as.matrix(x = x$par$psi_l)
  psi_l <- .FitPar(
    values = psi_l,
    name = "psi_l",
    free = lower.tri(x = psi_l, diag = TRUE) &
      !is.na(x = spec$psi$labels[shock, shock])
  )
  # pred_i = ... + sum_h (beta_ih + m_ih) psi_l_hj shock_j
  Shock <- function(i, j) {
    rows <- vars[!is.na(x = psi_l$labels[, j])]
    paste0(
      "(",
      spec$beta$labels[pred[i], shock[rows]],
      " + ",
      spec$beta_add$labels[pred[i], shock[rows]],
      ") * ",
      psi_l$labels[rows, j],
      " * ",
      rep(x = spec$states[shock[j]], times = length(x = rows))
    )
  }
  own <- spec
  own$beta$values[, shock] <- 0
  own$beta$labels[, shock] <- NA_character_
  own$beta_add <- NULL
  formulas <- vapply(
    X = seq_along(along.with = spec$states),
    FUN = function(i) {
      .DynrFormula(spec = own, i = i)
    },
    FUN.VALUE = character(length = 1)
  )
  for (i in vars) {
    for (j in vars[!is.na(x = diag(x = psi_l$labels))]) {
      formulas[pred[i]] <- paste(
        c(formulas[pred[i]], Shock(i = i, j = j)),
        collapse = " +\n      "
      )
    }
  }
  for (i in c("sigma0", "psi")) {
    spec[[i]]$values[shock, shock] <- diag(x = k)
    spec[[i]]$labels[shock, shock] <- NA_character_
  }
  spec$lambda$values[, shock] <- psi_l$values
  spec$lambda$labels[, shock] <- psi_l$labels
  spec$formulas <- formulas
  spec$psi_l <- psi_l
  spec
}
