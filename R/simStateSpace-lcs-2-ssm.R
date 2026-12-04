#' Latent Change Score Model in State Space Form
#'
#' This function returns the state space parameters
#' of the (multivariate) dual change score model
#' (McArdle, 2009)
#' for \eqn{k} observed variables,
#' ready for [SimSSMFixed()] and [SimSSMIVary()].
#'
#' @details
#'   The latent levels change by a constant slope
#'   plus proportional (self-feedback) and coupling effects
#'   of the previous levels,
#'   \deqn{
#'     \boldsymbol{\eta}^{\mathrm{level}}_{i, t}
#'     =
#'     \boldsymbol{\eta}^{\mathrm{level}}_{i, t - 1}
#'     +
#'     \Delta \boldsymbol{\eta}^{\mathrm{level}}_{i, t},
#'     \quad
#'     \Delta \boldsymbol{\eta}^{\mathrm{level}}_{i, t}
#'     =
#'     \boldsymbol{\eta}^{\mathrm{slope}}_{i}
#'     +
#'     \mathbf{B}
#'     \boldsymbol{\eta}^{\mathrm{level}}_{i, t - 1}
#'     +
#'     \boldsymbol{\zeta}_{i, t},
#'     \quad
#'     \mathbf{y}_{i, t}
#'     =
#'     \boldsymbol{\eta}^{\mathrm{level}}_{i, t}
#'     +
#'     \boldsymbol{\varepsilon}_{i, t} .
#'   }
#'   The diagonal of \eqn{\mathbf{B}} holds the self-feedback effects;
#'   \eqn{B_{j, l}} is the coupling effect of level \eqn{l}
#'   on the change in variable \eqn{j}.
#'   The state vector stacks the levels and the slopes;
#'   the transition matrix is
#'   \eqn{
#'     \left(
#'     \begin{array}{cc}
#'       \mathbf{I} + \mathbf{B} & \mathbf{I} \\
#'       \mathbf{0} & \mathbf{I}
#'     \end{array}
#'     \right)
#'   }.
#'   With `slope = FALSE`, the model has no constant slope
#'   (the proportional change model).
#'   The initial levels and slopes are given by `mu0` and `sigma0_l`.
#'
#' @param mu0 Numeric vector of length \eqn{2k}
#'   (\eqn{k} with `slope = FALSE`).
#'   Means of the levels at the first occasion, then of the slopes.
#' @param sigma0_l Numeric \eqn{2k \times 2k} matrix
#'   (\eqn{k \times k} with `slope = FALSE`).
#'   Cholesky factor (`t(chol(sigma0))`)
#'   of the covariance matrix of the levels at the first occasion
#'   and the slopes.
#' @param b Numeric \eqn{k \times k} matrix.
#'   Self-feedback (diagonal) and coupling (off-diagonal) effects.
#' @param psi_l Numeric \eqn{k \times k} matrix or `NULL`.
#'   Cholesky factor (`t(chol(psi))`)
#'   of the covariance matrix of the innovations of the changes.
#'   `NULL` means no innovations.
#' @param slope Logical.
#'   If `TRUE` (default), the model has constant slopes.
#' @inheritParams RICLPM2SSM
#' @inherit RICLPM2SSM return
#'
#' @references
#'   McArdle, J. J. (2009).
#'   Latent variable modeling of differences and changes
#'   with longitudinal data.
#'   *Annual Review of Psychology*, *60*, 577--605.
#'   \doi{10.1146/annurev.psych.60.110707.163612}
#'
#' @examples
#' LCS2SSM(
#'   mu0 = c(2, 1, 0.5, 0.4),
#'   sigma0_l = t(chol(diag(x = c(1, 1, 0.25, 0.25)))),
#'   b = matrix(data = c(-0.2, 0.2, 0.1, -0.3), nrow = 2),
#'   theta_l = diag(x = sqrt(0.2), nrow = 2)
#' )
#'
#' @family Model Translator Functions
#' @keywords simStateSpace translator
#' @export
LCS2SSM <- function(mu0,
                    sigma0_l,
                    b,
                    psi_l = NULL,
                    theta_l = NULL,
                    slope = TRUE) {
  stopifnot(
    "`slope` must be `TRUE` or `FALSE`." = isTRUE(x = slope) ||
      isFALSE(x = slope)
  )
  b <- as.matrix(x = b)
  k <- nrow(x = b)
  b <- .CheckModelPar(
    x = b,
    name = "b",
    dim = c(k, k)
  )
  p <- k * (1 + slope)
  mu0 <- .CheckModelPar(
    x = mu0,
    name = "mu0",
    dim = p
  )
  sigma0_l <- .CheckModelPar(
    x = sigma0_l,
    name = "sigma0_l",
    dim = c(p, p),
    lower = TRUE
  )
  zero_k <- matrix(data = 0, nrow = k, ncol = k)
  if (is.null(x = psi_l)) {
    psi_l <- zero_k
  } else {
    psi_l <- .CheckModelPar(
      x = psi_l,
      name = "psi_l",
      dim = c(k, k),
      lower = TRUE
    )
  }
  par <- list(
    mu0 = mu0,
    sigma0_l = sigma0_l,
    b = b,
    psi_l = psi_l,
    theta_l = theta_l,
    slope = slope
  )
  beta <- diag(x = k) + b
  lambda <- diag(x = k)
  prefix <- "level"
  if (slope) {
    beta <- rbind(
      cbind(beta, diag(x = k)),
      cbind(zero_k, diag(x = k))
    )
    psi_l <- .BlockDiag(blocks = list(psi_l, zero_k))
    lambda <- cbind(lambda, zero_k)
    prefix <- c(prefix, "slope")
  }
  .SSMModel(
    model = "lcs",
    par = par,
    mu0 = mu0,
    sigma0_l = sigma0_l,
    alpha = rep(x = 0, times = p),
    beta = beta,
    psi_l = psi_l,
    nu = rep(x = 0, times = k),
    lambda = lambda,
    theta_l = .ThetaL(
      theta_l = theta_l,
      k = k
    ),
    states = .StateNames(prefix = prefix, k = k),
    dynamic = seq_len(length.out = k)
  )
}
