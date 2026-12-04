#' Latent Curve Model with Structured Residuals in State Space Form
#'
#' This function returns the state space parameters
#' of the latent curve model with structured residuals
#' (LCM-SR; Curran et al., 2014)
#' for \eqn{k} observed variables,
#' ready for [SimSSMFixed()] and [SimSSMIVary()].
#'
#' @details
#'   Each variable has a linear trajectory
#'   (a random intercept and a random slope)
#'   and residuals around it that follow a first-order
#'   vector autoregression,
#'   \deqn{
#'     \mathbf{y}_{i, t}
#'     =
#'     \boldsymbol{\eta}^{\mathrm{level}}_{i, t}
#'     +
#'     \boldsymbol{\eta}^{\mathrm{residual}}_{i, t}
#'     +
#'     \boldsymbol{\varepsilon}_{i, t},
#'     \quad
#'     \boldsymbol{\eta}^{\mathrm{level}}_{i, t}
#'     =
#'     \boldsymbol{\eta}^{\mathrm{level}}_{i, t - 1}
#'     +
#'     \boldsymbol{\eta}^{\mathrm{slope}}_{i},
#'     \quad
#'     \boldsymbol{\eta}^{\mathrm{residual}}_{i, t}
#'     =
#'     \boldsymbol{\beta}
#'     \boldsymbol{\eta}^{\mathrm{residual}}_{i, t - 1}
#'     +
#'     \boldsymbol{\zeta}_{i, t},
#'   }
#'   where the level at the first occasion is the intercept.
#'   The state vector stacks the levels, the slopes, and the residuals.
#'   The growth factors are uncorrelated with the residuals;
#'   the residuals start at their stationary distribution
#'   (unless `sigma0_dyn_l` is given).
#'
#' @param mu_growth Numeric vector of length \eqn{2k}.
#'   Means of the intercepts, then of the slopes.
#' @param sigma_growth_l Numeric \eqn{2k \times 2k} matrix.
#'   Cholesky factor (`t(chol(sigma_growth))`)
#'   of the covariance matrix of the intercepts and slopes.
#' @param beta Numeric \eqn{k \times k} matrix.
#'   Autoregressive and cross-lagged effects of the residuals.
#' @param psi_l Numeric \eqn{k \times k} matrix.
#'   Cholesky factor (`t(chol(psi))`)
#'   of the process noise covariance matrix of the residuals.
#' @inheritParams RICLPM2SSM
#' @inherit RICLPM2SSM return
#'
#' @references
#'   Curran, P. J., Howard, A. L., Bainter, S. A., Lane, S. T.,
#'   & McGinley, J. S. (2014).
#'   The separation of between-person and within-person components
#'   of individual change over time:
#'   A latent curve model with structured residuals.
#'   *Journal of Consulting and Clinical Psychology*, *82*(5), 879--894.
#'   \doi{10.1037/a0035297}
#'
#' @examples
#' LCMSR2SSM(
#'   mu_growth = c(2, 1, 0.5, 0.3),
#'   sigma_growth_l = t(chol(diag(x = c(1, 1, 0.1, 0.1)))),
#'   beta = matrix(data = c(0.40, 0.10, 0.15, 0.30), nrow = 2),
#'   psi_l = t(chol(matrix(data = c(0.4, 0.1, 0.1, 0.4), nrow = 2)))
#' )
#'
#' @family Model Translator Functions
#' @keywords simStateSpace translator
#' @export
LCMSR2SSM <- function(mu_growth,
                      sigma_growth_l,
                      beta,
                      psi_l,
                      theta_l = NULL,
                      sigma0_dyn_l = NULL) {
  beta <- as.matrix(x = beta)
  k <- nrow(x = beta)
  beta <- .CheckModelPar(
    x = beta,
    name = "beta",
    dim = c(k, k)
  )
  mu_growth <- .CheckModelPar(
    x = mu_growth,
    name = "mu_growth",
    dim = 2 * k
  )
  sigma_growth_l <- .CheckModelPar(
    x = sigma_growth_l,
    name = "sigma_growth_l",
    dim = c(2 * k, 2 * k),
    lower = TRUE
  )
  psi_l <- .CheckModelPar(
    x = psi_l,
    name = "psi_l",
    dim = c(k, k),
    lower = TRUE
  )
  zero_k <- matrix(data = 0, nrow = k, ncol = k)
  .SSMModel(
    model = "lcmsr",
    par = list(
      mu_growth = mu_growth,
      sigma_growth_l = sigma_growth_l,
      beta = beta,
      psi_l = psi_l,
      theta_l = theta_l,
      sigma0_dyn_l = sigma0_dyn_l
    ),
    mu0 = c(mu_growth, rep(x = 0, times = k)),
    sigma0_l = .BlockDiag(
      blocks = list(
        sigma_growth_l,
        .DynamicL(
          beta = beta,
          psi_l = psi_l,
          sigma0_dyn_l = sigma0_dyn_l
        )
      )
    ),
    alpha = rep(x = 0, times = 3 * k),
    beta = .BlockDiag(
      blocks = list(
        rbind(
          cbind(diag(x = k), diag(x = k)),
          cbind(zero_k, diag(x = k))
        ),
        beta
      )
    ),
    psi_l = .BlockDiag(blocks = list(zero_k, zero_k, psi_l)),
    nu = rep(x = 0, times = k),
    lambda = cbind(diag(x = k), zero_k, diag(x = k)),
    theta_l = .ThetaL(
      theta_l = theta_l,
      k = k
    ),
    states = .StateNames(prefix = c("level", "slope", "residual"), k = k),
    dynamic = 2L * k + seq_len(length.out = k)
  )
}
