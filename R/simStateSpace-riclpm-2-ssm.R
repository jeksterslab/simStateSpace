#' Random Intercept Cross-Lagged Panel Model in State Space Form
#'
#' This function returns the state space parameters
#' of the random intercept cross-lagged panel model
#' (RI-CLPM; Hamaker et al., 2015)
#' for \eqn{k} observed variables,
#' ready for [SimSSMFixed()] and [SimSSMIVary()].
#'
#' @details
#'   The observed scores are the sum of stable traits
#'   (random intercepts)
#'   and within-person components that follow a first-order
#'   vector autoregression,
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
#'     \boldsymbol{\zeta}_{i, t},
#'   }
#'   with
#'   \eqn{
#'     \boldsymbol{\eta}^{\mathrm{trait}}_{i}
#'     \sim
#'     \mathcal{N}(\boldsymbol{\mu}, \boldsymbol{\Sigma}_{\mathrm{trait}})
#'   },
#'   \eqn{
#'     \boldsymbol{\zeta}_{i, t}
#'     \sim
#'     \mathcal{N}(\mathbf{0}, \boldsymbol{\Psi})
#'   },
#'   and
#'   \eqn{
#'     \boldsymbol{\varepsilon}_{i, t}
#'     \sim
#'     \mathcal{N}(\mathbf{0}, \boldsymbol{\Theta})
#'   }
#'   (zero by default, as in the RI-CLPM).
#'   The state vector stacks the traits and the within-person components.
#'   The traits have an identity transition and no process noise;
#'   the within-person components start at their stationary distribution
#'   (unless `sigma0_dyn_l` is given)
#'   and are uncorrelated with the traits.
#'
#' @param mu Numeric vector of length \eqn{k}.
#'   Means of the traits (the grand means of the observed variables).
#' @param sigma_trait_l Numeric \eqn{k \times k} matrix.
#'   Cholesky factor (`t(chol(sigma_trait))`)
#'   of the covariance matrix of the traits.
#' @param beta Numeric \eqn{k \times k} matrix.
#'   Autoregressive and cross-lagged effects of the dynamic states.
#' @param psi_l Numeric \eqn{k \times k} matrix.
#'   Cholesky factor (`t(chol(psi))`)
#'   of the process noise covariance matrix of the dynamic states.
#' @param theta_l Numeric \eqn{k \times k} matrix or `NULL`.
#'   Cholesky factor (`t(chol(theta))`)
#'   of the measurement error covariance matrix.
#'   `NULL` means no measurement error.
#' @param sigma0_dyn_l Numeric matrix or `NULL`.
#'   Cholesky factor of the covariance matrix
#'   of the dynamic states at the first occasion.
#'   `NULL` (default) uses their stationary covariance matrix,
#'   which requires a stable `beta`.
#'
#' @return Returns an object of class `c("<model>", "ssmmodel")`,
#'   a list with the elements
#'   - `mu0`, `sigma0_l`, `alpha`, `beta`, `psi_l`, `nu`, `lambda`,
#'     `theta_l`: the state space parameters,
#'     named as the arguments of [SimSSMFixed()];
#'   - `states`: names of the states;
#'   - `dynamic`: indices of the dynamic states
#'     (the states that carry the lagged effects);
#'   - `model`: name of the model;
#'   - `par`: the model parameters as given.
#'
#' @references
#'   Hamaker, E. L., Kuiper, R. M., & Grasman, R. P. P. P. (2015).
#'   A critique of the cross-lagged panel model.
#'   *Psychological Methods*, *20*(1), 102--116.
#'   \doi{10.1037/a0038889}
#'
#' @examples
#' ssm <- RICLPM2SSM(
#'   mu = c(3, 2),
#'   sigma_trait_l = t(chol(matrix(data = c(1, 0.5, 0.5, 1), nrow = 2))),
#'   beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
#'   psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
#' )
#' ssm
#' sim <- SimSSMFixed(
#'   n = 5,
#'   time = 4,
#'   mu0 = ssm$mu0,
#'   sigma0_l = ssm$sigma0_l,
#'   alpha = ssm$alpha,
#'   beta = ssm$beta,
#'   psi_l = ssm$psi_l,
#'   nu = ssm$nu,
#'   lambda = ssm$lambda,
#'   theta_l = ssm$theta_l
#' )
#' head(as.data.frame(sim))
#'
#' @family Model Translator Functions
#' @keywords simStateSpace translator
#' @export
RICLPM2SSM <- function(mu,
                       sigma_trait_l,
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
  .TraitDynamic2SSM(
    model = "riclpm",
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
    prefix = "within"
  )
}
