#' Stable Trait, Autoregressive Trait, and State Model
#' in State Space Form
#'
#' This function returns the state space parameters
#' of the (multivariate) stable trait, autoregressive trait,
#' and state model
#' (STARTS; Kenny & Zautra, 1995, 2001)
#' for \eqn{k} observed variables,
#' ready for [SimSSMFixed()] and [SimSSMIVary()].
#'
#' @details
#'   The observed scores are the sum of stable traits,
#'   autoregressive traits that follow a first-order
#'   vector autoregression
#'   (cross-lagged effects sit at this level),
#'   and states (occasion-specific variance),
#'   \deqn{
#'     \mathbf{y}_{i, t}
#'     =
#'     \boldsymbol{\eta}^{\mathrm{trait}}_{i}
#'     +
#'     \boldsymbol{\eta}^{\mathrm{ar}}_{i, t}
#'     +
#'     \boldsymbol{\varepsilon}_{i, t},
#'     \quad
#'     \boldsymbol{\eta}^{\mathrm{ar}}_{i, t}
#'     =
#'     \boldsymbol{\beta}
#'     \boldsymbol{\eta}^{\mathrm{ar}}_{i, t - 1}
#'     +
#'     \boldsymbol{\zeta}_{i, t},
#'   }
#'   with the state variance
#'   \eqn{
#'     \boldsymbol{\varepsilon}_{i, t}
#'     \sim
#'     \mathcal{N}(\mathbf{0}, \boldsymbol{\Theta})
#'   }.
#'   The state space form is that of [RICLPM2SSM()]
#'   with a nonzero \eqn{\boldsymbol{\Theta}}.
#'
#' @inheritParams RICLPM2SSM
#' @param theta_l Numeric \eqn{k \times k} matrix.
#'   Cholesky factor (`t(chol(theta))`)
#'   of the covariance matrix of the states.
#' @inherit RICLPM2SSM return
#'
#' @references
#'   Kenny, D. A., & Zautra, A. (1995).
#'   The trait-state-error model for multiwave data.
#'   *Journal of Consulting and Clinical Psychology*, *63*(1), 52--59.
#'   \doi{10.1037/0022-006X.63.1.52}
#'
#'   Kenny, D. A., & Zautra, A. (2001).
#'   Trait-state models for longitudinal data.
#'   In L. M. Collins & A. G. Sayer (Eds.),
#'   *New methods for the analysis of change* (pp. 243--263).
#'   American Psychological Association.
#'   \doi{10.1037/10409-008}
#'
#' @examples
#' ssm <- STARTS2SSM(
#'   mu = 3,
#'   sigma_trait_l = sqrt(0.5),
#'   beta = 0.6,
#'   psi_l = sqrt(0.32),
#'   theta_l = sqrt(0.3)
#' )
#' ssm
#'
#' @family Model Translator Functions
#' @keywords simStateSpace translator
#' @export
STARTS2SSM <- function(mu,
                       sigma_trait_l,
                       beta,
                       psi_l,
                       theta_l,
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
  theta_l <- .CheckModelPar(
    x = theta_l,
    name = "theta_l",
    dim = c(k, k),
    lower = TRUE
  )
  .TraitDynamic2SSM(
    model = "starts",
    par = list(
      mu = mu,
      sigma_trait_l = sigma_trait_l,
      beta = beta,
      psi_l = psi_l,
      theta_l = theta_l,
      sigma0_dyn_l = sigma0_dyn_l
    ),
    mu = mu,
    sigma_trait_l = sigma_trait_l,
    beta_dyn = beta,
    psi_dyn_l = psi_l,
    theta_l = theta_l,
    sigma0_dyn_l = sigma0_dyn_l,
    prefix = "ar"
  )
}
