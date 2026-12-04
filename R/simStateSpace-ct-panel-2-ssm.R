#' Continuous-Time Panel Model with Traits in State Space Form
#'
#' This function returns the state space parameters
#' of a continuous-time panel model:
#' stable traits plus within-person components that follow
#' an Ornstein-Uhlenbeck process,
#' observed with measurement error,
#' for \eqn{k} observed variables.
#' The discrete-time parameters at the interval `delta_t`
#' are ready for [SimSSMFixed()];
#' the continuous-time parameters (element `linsde`)
#' are ready for [SimSSMLinSDEFixed()],
#' which also takes irregular intervals.
#'
#' @details
#'   \deqn{
#'     \mathbf{y}_{i}(t)
#'     =
#'     \boldsymbol{\eta}^{\mathrm{trait}}_{i}
#'     +
#'     \boldsymbol{\eta}^{\mathrm{within}}_{i}(t)
#'     +
#'     \boldsymbol{\varepsilon}_{i}(t),
#'     \quad
#'     \mathrm{d} \boldsymbol{\eta}^{\mathrm{within}}_{i}(t)
#'     =
#'     \boldsymbol{\Phi}
#'     \boldsymbol{\eta}^{\mathrm{within}}_{i}(t)
#'     \mathrm{d}t
#'     +
#'     \boldsymbol{\Sigma}^{\frac{1}{2}}
#'     \mathrm{d}\mathbf{W}_{i}(t) .
#'   }
#'   The traits have zero drift and no diffusion.
#'   The exact discretization at `delta_t` follows [LinSDE2SSM()].
#'   The within-person components start at their stationary distribution
#'   (unless `sigma0_dyn_l` is given),
#'   which requires a Hurwitz `phi`.
#'
#' @inheritParams RICLPM2SSM
#' @param phi Numeric \eqn{k \times k} matrix.
#'   Drift matrix of the within-person components.
#' @param sigma_l Numeric \eqn{k \times k} matrix.
#'   Cholesky factor (`t(chol(sigma))`)
#'   of the diffusion covariance matrix of the within-person components.
#' @param delta_t Positive number.
#'   Time interval of the discrete-time parameters.
#' @return Returns the list of [RICLPM2SSM()] (class
#'   `c("ctpanel", "ssmmodel")`),
#'   with the discrete-time parameters at `delta_t`, plus
#'   - `delta_t`: the time interval;
#'   - `linsde`: a list with `iota`, `phi`, and `sigma_l`
#'     of the full state vector
#'     (arguments of [SimSSMLinSDEFixed()]).
#'
#' @examples
#' ssm <- CTPanel2SSM(
#'   mu = c(0, 0),
#'   sigma_trait_l = diag(x = 0.5, nrow = 2),
#'   phi = matrix(data = c(-0.7, 0.2, 0.1, -0.7), nrow = 2),
#'   sigma_l = diag(x = 0.8, nrow = 2),
#'   theta_l = diag(x = 0.4, nrow = 2),
#'   delta_t = 0.5
#' )
#' ssm
#' # irregular intervals
#' sim <- SimSSMLinSDEFixed(
#'   n = 5,
#'   time = 4,
#'   delta_t = c(0.5, 1.5, 0.75),
#'   mu0 = ssm$mu0,
#'   sigma0_l = ssm$sigma0_l,
#'   iota = ssm$linsde$iota,
#'   phi = ssm$linsde$phi,
#'   sigma_l = ssm$linsde$sigma_l,
#'   nu = ssm$nu,
#'   lambda = ssm$lambda,
#'   theta_l = ssm$theta_l
#' )
#' head(as.data.frame(sim))
#'
#' @family Model Translator Functions
#' @keywords simStateSpace translator
#' @export
CTPanel2SSM <- function(mu,
                        sigma_trait_l,
                        phi,
                        sigma_l,
                        theta_l = NULL,
                        delta_t = 1.0,
                        sigma0_dyn_l = NULL) {
  k <- length(x = mu)
  mu <- .CheckModelPar(
    x = mu,
    name = "mu",
    dim = k
  )
  phi <- .CheckModelPar(
    x = phi,
    name = "phi",
    dim = c(k, k)
  )
  sigma_l <- .CheckModelPar(
    x = sigma_l,
    name = "sigma_l",
    dim = c(k, k),
    lower = TRUE
  )
  stopifnot(
    "`delta_t` must be a positive number." = is.numeric(x = delta_t) &&
      length(x = delta_t) == 1L && is.finite(x = delta_t) && delta_t > 0
  )
  if (is.null(x = sigma0_dyn_l) && SpectralAbscissa(x = phi) >= 0) {
    stop(
      paste0(
        "`phi` is not Hurwitz,",
        " so the within-person components have no stationary distribution;",
        " give `sigma0_dyn_l`."
      )
    )
  }
  within <- .LinSDE2SSM(
    iota = rep(x = 0, times = k),
    phi = phi,
    sigma_l = sigma_l,
    delta_t = delta_t
  )
  zero_k <- matrix(data = 0, nrow = k, ncol = k)
  .TraitDynamic2SSM(
    model = "ctpanel",
    par = list(
      mu = mu,
      sigma_trait_l = sigma_trait_l,
      phi = phi,
      sigma_l = sigma_l,
      theta_l = theta_l,
      delta_t = delta_t,
      sigma0_dyn_l = sigma0_dyn_l
    ),
    mu = mu,
    sigma_trait_l = sigma_trait_l,
    beta_dyn = within$beta,
    psi_dyn_l = within$psi_l,
    theta_l = theta_l,
    sigma0_dyn_l = sigma0_dyn_l,
    prefix = "within",
    delta_t = delta_t,
    linsde = list(
      iota = rep(x = 0, times = 2 * k),
      phi = .BlockDiag(blocks = list(zero_k, phi)),
      sigma_l = .BlockDiag(blocks = list(zero_k, sigma_l))
    )
  )
}
