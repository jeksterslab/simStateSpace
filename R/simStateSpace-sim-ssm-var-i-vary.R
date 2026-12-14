#' Simulate Data from the Vector Autoregressive Model
#' (Individual-Varying Parameters)
#'
#' This function simulates data from the
#' vector autoregressive model
#' using a state space model parameterization.
#' It assumes that the parameters can vary
#' across individuals.
#'
#' @details Parameters can vary across individuals
#'   by providing a list of parameter values.
#'   If the length of any of the parameters
#'   (`mu0`,
#'   `sigma0_l`,
#'   `alpha`,
#'   `beta`,
#'   `psi_l`,
#'   or
#'   `gamma`)
#'   is less than `n`,
#'   the function will cycle through the available values.
#'
#'   For individual \eqn{i},
#'   the type 0 model of [SimSSMVARFixed()] becomes
#'   \eqn{\boldsymbol{y}_{i, t} = \boldsymbol{\eta}_{i, t}} and
#'   \deqn{
#'     \boldsymbol{\eta}_{i, t}
#'     =
#'     \boldsymbol{\alpha}_{i}
#'     +
#'     \boldsymbol{\beta}_{i}
#'     \boldsymbol{\eta}_{i, t - 1}
#'     +
#'     \boldsymbol{\zeta}_{i, t},
#'     \quad
#'     \mathrm{with}
#'     \quad
#'     \boldsymbol{\zeta}_{i, t}
#'     \sim
#'     \mathcal{N}
#'     \left(
#'     \boldsymbol{0},
#'     \boldsymbol{\Psi}_{i}
#'     \right)
#'   }
#'   with the initial condition
#'   \eqn{
#'     \boldsymbol{\eta}_{i, 0}
#'     \sim
#'     \mathcal{N}
#'     \left(
#'     \boldsymbol{\mu}_{0, i},
#'     \boldsymbol{\Sigma}_{0, i}
#'     \right)
#'   }.
#'
#'   The covariate coefficients of type 1
#'   (\eqn{\boldsymbol{\Gamma}_{i}})
#'   vary across individuals in the same way.
#'   The covariates enter the latent variables
#'   from the second occasion on.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param type Integer.
#'   State space model type.
#'   See Details in [SimSSMVARFixed()] for more information.
#' @inheritParams SimSSMIVary
#' @inherit SimSSMFixed return
#' @inherit SimSSMVARFixed references
#'
#' @examples
#' # Prepare parameters --------------------------------------------------------
#' # In this example, beta varies across individuals.
#' set.seed(42)
#' ## number of individuals
#' n <- 5
#' ## time points
#' time <- 50
#' ## dynamic structure
#' p <- 3
#' mu0 <- list(
#'   rep(x = 0, times = p)
#' )
#' sigma0 <- 0.001 * diag(p)
#' sigma0_l <- list(
#'   t(chol(sigma0))
#' )
#' alpha <- list(
#'   rep(x = 0, times = p)
#' )
#' beta <- list(
#'   0.1 * diag(p),
#'   0.2 * diag(p),
#'   0.3 * diag(p),
#'   0.4 * diag(p),
#'   0.5 * diag(p)
#' )
#' psi <- 0.001 * diag(p)
#' psi_l <- list(
#'   t(chol(psi))
#' )
#' ## covariates
#' j <- 2
#' x <- lapply(
#'   X = seq_len(n),
#'   FUN = function(i) {
#'     matrix(
#'       data = stats::rnorm(n = time * j),
#'       nrow = j,
#'       ncol = time
#'     )
#'   }
#' )
#' gamma <- list(
#'   diag(x = 0.10, nrow = p, ncol = j)
#' )
#'
#' # Type 0 --------------------------------------------------------------------
#' ssm <- SimSSMVARIVary(
#'   n = n,
#'   time = time,
#'   mu0 = mu0,
#'   sigma0_l = sigma0_l,
#'   alpha = alpha,
#'   beta = beta,
#'   psi_l = psi_l,
#'   type = 0
#' )
#'
#' plot(ssm)
#'
#' # Type 1 --------------------------------------------------------------------
#' ssm <- SimSSMVARIVary(
#'   n = n,
#'   time = time,
#'   mu0 = mu0,
#'   sigma0_l = sigma0_l,
#'   alpha = alpha,
#'   beta = beta,
#'   psi_l = psi_l,
#'   type = 1,
#'   x = x,
#'   gamma = gamma
#' )
#'
#' plot(ssm)
#'
#' @family Vector Autoregressive Model Functions
#' @keywords simStateSpace sim var
#' @export
SimSSMVARIVary <- function(n,
                           time,
                           mu0,
                           sigma0_l,
                           alpha,
                           beta,
                           psi_l,
                           type = 0,
                           x = NULL,
                           gamma = NULL) {
  covariates <- FALSE
  if (type > 0) {
    covariates <- TRUE
  }
  call <- match.call()
  args <- list(
    n = n,
    time = time,
    mu0 = mu0,
    sigma0_l = sigma0_l,
    alpha = alpha,
    beta = beta,
    psi_l = psi_l,
    type = type,
    x = x,
    gamma = gamma
  )
  model <- list(
    model = "var",
    covariates = covariates,
    fixed = FALSE,
    vary_i = TRUE
  )
  fun <- "SimSSMVARIVary"
  .CheckSimulation(
    n = n,
    time = time,
    delta_t = 1.0,
    par = list(
      mu0 = mu0,
      sigma0_l = sigma0_l,
      alpha = alpha,
      beta = beta,
      psi_l = psi_l
    ),
    type = type,
    types = 0:1,
    x = x,
    gamma = gamma,
    fixed = FALSE
  )
  data <- .SimSSMData(
    n = n,
    time = time,
    delta_t = 1.0,
    mu0 = mu0,
    sigma0_l = sigma0_l,
    alpha = alpha,
    beta = beta,
    psi_l = psi_l,
    type = type,
    x = x,
    gamma = gamma,
    fixed = FALSE
  )
  out <- list(
    call = call,
    args = args,
    model = model,
    data = data,
    fun = fun
  )
  class(x = out) <- c(
    "simstatespace",
    class(x = out)
  )
  out
}
