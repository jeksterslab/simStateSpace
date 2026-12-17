#' Pulse Response of a State Space Model
#'
#' This function returns the effect of a one-time unit shift
#' (a pulse) in the dynamic state of each variable
#' on the expected value of each observed variable
#' `lag` occasions later.
#'
#' @details
#'   The effect of a unit pulse in the dynamic state of variable \eqn{j}
#'   at occasion \eqn{t} on observed variable \eqn{l}
#'   at occasion \eqn{t + h} is
#'   \deqn{
#'     \tau_{l j}(h)
#'     =
#'     \left[
#'       \boldsymbol{\Lambda} \boldsymbol{\beta}^{h}
#'     \right]_{l, d_{j}},
#'   }
#'   where \eqn{d_{j}} is the index of the dynamic state of variable
#'   \eqn{j} (element `dynamic` of a translator's result).
#'   Traits, levels, slopes, and occasion-specific terms
#'   are not shifted.
#'   In a model sampled at a constant interval \eqn{\Delta t},
#'   \eqn{\boldsymbol{\beta}^{h} = \exp(\boldsymbol{\Phi} h \Delta t)}.
#'   Because the effects are defined by variable,
#'   they can be compared across models.
#'   With `std = TRUE`, each effect is multiplied by
#'   \eqn{\sigma_{d_{j}} / \sigma_{d_{l}}},
#'   the standard deviations of the dynamic states
#'   at the first occasion
#'   (their stationary standard deviations,
#'   unless the model was given `sigma0_dyn_l`).
#'
#' @param x List with the elements `beta`, `lambda`, `sigma0_l`,
#'   and `dynamic`,
#'   for example, the result of a translator such as [RICLPM2SSM()].
#' @param lag Positive integer vector.
#'   Number of occasions after the pulse.
#' @param std Logical.
#'   If `TRUE`, standardize the effects;
#'   every dynamic state needs a positive variance.
#'
#' @return Returns a data frame with the columns
#'   `lag`, `from` (the variable whose dynamic state is shifted),
#'   `to` (the observed variable), and `effect`.
#'
#' @examples
#' ssm <- RICLPM2SSM(
#'   mu = c(3, 2),
#'   sigma_trait_l = t(chol(matrix(data = c(1, 0.5, 0.5, 1), nrow = 2))),
#'   beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
#'   psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
#' )
#' SSMPulse(x = ssm, lag = 1:3)
#'
#' @family Population Value Functions
#' @keywords simStateSpace population
#' @export
SSMPulse <- function(x,
                     lag = 1,
                     std = FALSE) {
  stopifnot(
    "`lag` must hold positive integers." = is.numeric(x = lag) &&
      length(x = lag) > 0 && all(is.finite(x = lag)) && all(lag >= 1) &&
      all(lag == round(x = lag)),
    "`std` must be `TRUE` or `FALSE`." = isTRUE(x = std) || isFALSE(x = std),
    "`x` needs the element `dynamic`." = !is.null(x = x$dynamic)
  )
  lambda <- as.matrix(x = x$lambda)
  beta <- as.matrix(x = x$beta)
  dynamic <- x$dynamic
  k <- nrow(x = lambda)
  if (length(x = dynamic) != k) {
    stop("`x$dynamic` must have one state per observed variable.")
  }
  ratio <- matrix(data = 1, nrow = k, ncol = k)
  if (std) {
    sd_dyn <- .DynamicSD(x = x)
    ratio <- outer(X = 1 / sd_dyn, Y = sd_dyn)
  }
  varnames <- paste0("y", seq_len(length.out = k))
  out <- lapply(
    X = sort(x = unique(x = lag)),
    FUN = function(h) {
      power <- diag(x = nrow(x = beta))
      for (i in seq_len(length.out = h)) {
        power <- beta %*% power
      }
      effect <- (lambda %*% power)[, dynamic, drop = FALSE] * ratio
      data.frame(
        lag = h,
        from = rep(x = varnames, each = k),
        to = rep(x = varnames, times = k),
        effect = as.vector(x = effect)
      )
    }
  )
  do.call(what = "rbind", args = out)
}
