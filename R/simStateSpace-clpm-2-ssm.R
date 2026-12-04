#' Cross-Lagged Panel Model in State Space Form
#'
#' This function returns the state space parameters
#' of the cross-lagged panel model (CLPM)
#' for \eqn{k} observed variables,
#' ready for [SimSSMFixed()] and [SimSSMIVary()].
#'
#' @details
#'   The observed scores follow a first-order vector autoregression
#'   around the means \eqn{\boldsymbol{\mu}},
#'   \deqn{
#'     \boldsymbol{\eta}_{i, t}
#'     =
#'     \left( \mathbf{I} - \boldsymbol{\beta} \right) \boldsymbol{\mu}
#'     +
#'     \boldsymbol{\beta}
#'     \boldsymbol{\eta}_{i, t - 1}
#'     +
#'     \boldsymbol{\zeta}_{i, t},
#'     \quad
#'     \mathbf{y}_{i, t}
#'     =
#'     \boldsymbol{\eta}_{i, t}
#'     +
#'     \boldsymbol{\varepsilon}_{i, t},
#'   }
#'   with no person-specific means (no traits).
#'   The process starts at its stationary distribution
#'   (unless `sigma0_dyn_l` is given).
#'
#' @inheritParams RICLPM2SSM
#' @param mu Numeric vector of length \eqn{k}.
#'   Means of the observed variables.
#' @inherit RICLPM2SSM return
#'
#' @examples
#' CLPM2SSM(
#'   mu = c(3, 2),
#'   beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
#'   psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
#' )
#'
#' @family Model Translator Functions
#' @keywords simStateSpace translator
#' @export
CLPM2SSM <- function(mu,
                     beta,
                     psi_l,
                     theta_l = NULL,
                     sigma0_dyn_l = NULL) {
  k <- length(x = mu)
  mu <- .CheckModelPar(
    x = mu,
    name = "mu",
    dim = k
  )
  beta <- .CheckModelPar(
    x = beta,
    name = "beta",
    dim = c(k, k)
  )
  psi_l <- .CheckModelPar(
    x = psi_l,
    name = "psi_l",
    dim = c(k, k),
    lower = TRUE
  )
  .SSMModel(
    model = "clpm",
    par = list(
      mu = mu,
      beta = beta,
      psi_l = psi_l,
      theta_l = theta_l,
      sigma0_dyn_l = sigma0_dyn_l
    ),
    mu0 = mu,
    sigma0_l = .DynamicL(
      beta = beta,
      psi_l = psi_l,
      sigma0_dyn_l = sigma0_dyn_l
    ),
    alpha = as.vector(x = (diag(x = k) - beta) %*% mu),
    beta = beta,
    psi_l = psi_l,
    nu = rep(x = 0, times = k),
    lambda = diag(x = k),
    theta_l = .ThetaL(
      theta_l = theta_l,
      k = k
    ),
    states = .StateNames(prefix = "process", k = k),
    dynamic = seq_len(length.out = k)
  )
}
