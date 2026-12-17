#' General Cross-Lagged Panel Model in State Space Form
#'
#' This function returns the state space parameters
#' of the stationary core of the general cross-lagged panel model
#' (GCLM; Zyphur et al., 2020):
#' random intercepts plus a first-order vector autoregressive
#' moving average process,
#' for \eqn{k} observed variables,
#' ready for [SimSSMFixed()] and [SimSSMIVary()].
#'
#' @details
#'   \deqn{
#'     \mathbf{y}_{i, t}
#'     =
#'     \boldsymbol{\eta}^{\mathrm{trait}}_{i}
#'     +
#'     \boldsymbol{\eta}^{\mathrm{within}}_{i, t}
#'     +
#'     \boldsymbol{\varepsilon}_{i, t},
#'     \quad
#'     \boldsymbol{\eta}^{\mathrm{within}}_{i, t}
#'     =
#'     \boldsymbol{\beta}
#'     \boldsymbol{\eta}^{\mathrm{within}}_{i, t - 1}
#'     +
#'     \mathbf{M}
#'     \boldsymbol{\zeta}_{i, t - 1}
#'     +
#'     \boldsymbol{\zeta}_{i, t},
#'   }
#'   where \eqn{\mathbf{M}} holds the moving average
#'   (lagged shock) effects.
#'   The state vector stacks the traits, the within-person components,
#'   and the shocks \eqn{\boldsymbol{\zeta}_{i, t}},
#'   so that the shock enters both the within-person components
#'   and the shock states.
#'   Time-varying loadings of the unit effects
#'   and occasion-specific effects of the full GCLM are not included.
#'
#' @inheritParams RICLPM2SSM
#' @param m Numeric \eqn{k \times k} matrix.
#'   Moving average (lagged shock) effects.
#' @param sigma0_dyn_l Numeric \eqn{2k \times 2k} matrix or `NULL`.
#'   Cholesky factor of the covariance matrix
#'   of the within-person components and shocks at the first occasion.
#'   `NULL` (default) uses their stationary covariance matrix,
#'   which requires a stable `beta`.
#'   [SSM2Lavaan()], [SSM2OpenMx()], and [SSM2Dynr()] fit the model
#'   with a first shock that has the covariance matrix
#'   \eqn{\boldsymbol{\Psi}}, as every other shock,
#'   and stop when `sigma0_dyn_l` gives it another one.
#' @inherit RICLPM2SSM return
#'
#' @references
#'   Zyphur, M. J., Allison, P. D., Tay, L., Voelkle, M. C.,
#'   Preacher, K. J., Zhang, Z., Hamaker, E. L., Shamsollahi, A.,
#'   Pierides, D. C., Koval, P., & Diener, E. (2020).
#'   From data to causes I: Building a general cross-lagged panel model
#'   (GCLM).
#'   *Organizational Research Methods*, *23*(4), 651--687.
#'   \doi{10.1177/1094428119847278}
#'
#' @examples
#' GCLM2SSM(
#'   mu = c(0, 0),
#'   sigma_trait_l = t(chol(matrix(data = c(0.5, 0.25, 0.25, 0.5), nrow = 2))),
#'   beta = matrix(data = c(0.5, 0.2, 0.1, 0.5), nrow = 2),
#'   m = matrix(data = c(0.2, 0.1, 0.1, 0.2), nrow = 2),
#'   psi_l = t(chol(matrix(data = c(0.4, 0.12, 0.12, 0.4), nrow = 2)))
#' )
#'
#' @family Model Translator Functions
#' @keywords simStateSpace translator
#' @export
GCLM2SSM <- function(mu,
                     sigma_trait_l,
                     beta,
                     m,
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
  m <- .CheckModelPar(
    x = m,
    name = "m",
    dim = c(k, k)
  )
  psi_l <- .CheckModelPar(
    x = psi_l,
    name = "psi_l",
    dim = c(k, k),
    lower = TRUE
  )
  zero_k <- matrix(data = 0, nrow = k, ncol = k)
  .TraitDynamic2SSM(
    model = "gclm",
    par = list(
      mu = mu,
      sigma_trait_l = sigma_trait_l,
      beta = beta,
      m = m,
      psi_l = psi_l,
      theta_l = theta_l,
      sigma0_dyn_l = sigma0_dyn_l
    ),
    mu = mu,
    sigma_trait_l = sigma_trait_l,
    beta_dyn = rbind(
      cbind(beta, m),
      cbind(zero_k, zero_k)
    ),
    psi_dyn_l = rbind(
      cbind(psi_l, zero_k),
      cbind(psi_l, zero_k)
    ),
    theta_l = theta_l,
    sigma0_dyn_l = sigma0_dyn_l,
    prefix = c("within", "shock")
  )
}
