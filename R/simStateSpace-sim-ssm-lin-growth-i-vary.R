#' Simulate Data from the
#' Linear Growth Curve Model
#' (Individual-Varying Parameters)
#'
#' This function simulates data from the
#' linear growth curve model.
#' It assumes that the parameters can vary
#' across individuals.
#'
#' @details Parameters can vary across individuals
#'   by providing a list of parameter values.
#'   If the length of any of the parameters
#'   (`mu0`,
#'   `sigma0_l`,
#'   `theta_l`,
#'   `gamma`, or
#'   `kappa`)
#'   is less than `n`,
#'   the function will cycle through the available values.
#'
#'   For individual \eqn{i},
#'   the type 0 model of [SimSSMLinGrowth()] becomes
#'   \deqn{
#'     Y_{i, t}
#'     =
#'     \left(
#'     \begin{array}{cc}
#'       1 & 0 \\
#'     \end{array}
#'     \right)
#'     \boldsymbol{\eta}_{i, t}
#'     +
#'     \varepsilon_{i, t},
#'     \quad
#'     \mathrm{with}
#'     \quad
#'     \varepsilon_{i, t}
#'     \sim
#'     \mathcal{N}
#'     \left(
#'     0,
#'     \theta_{i}
#'     \right)
#'   }
#'   and
#'   \deqn{
#'     \boldsymbol{\eta}_{i, t}
#'     =
#'     \left(
#'     \begin{array}{cc}
#'       1 & 1 \\
#'       0 & 1 \\
#'     \end{array}
#'     \right)
#'     \boldsymbol{\eta}_{i, t - 1}
#'   }
#'   where
#'   \eqn{
#'     \boldsymbol{\eta}_{i, t}
#'     =
#'     \left( \eta_{0_{i, t}}, \eta_{1_{i, t}} \right)^{\prime}
#'   }
#'   holds the intercept and the slope,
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
#'   The covariate coefficients of types 1 and 2
#'   (\eqn{\boldsymbol{\Gamma}_{i}} and \eqn{\boldsymbol{\kappa}_{i}})
#'   vary across individuals in the same way.
#'   The covariates enter the latent variables
#'   from the second occasion on.
#'
#' @param type Integer.
#'   State space model type.
#'   See Details in [SimSSMLinGrowth()] for more information.
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param mu0 A list of numeric vectors.
#'   Each element of the list
#'   is a vector of length two.
#'   The first element is the mean of the intercept,
#'   and the second element is the mean of the slope.
#' @param sigma0_l A list of numeric matrices.
#'   Each element of the list is the
#'   Cholesky factorization (`t(chol(sigma0))`)
#'   of the covariance matrix
#'   of the intercept and the slope.
#' @param theta_l A list numeric values.
#'   Each element of the list
#'   is the square root of the common measurement error variance.
#' @inheritParams SimSSMIVary
#'
#' @inherit SimSSMFixed return
#' @inherit SimSSMLinGrowth references
#'
#' @examples
#' # Prepare parameters --------------------------------------------------------
#' # In this example, the mean vector of the intercept and slope vary.
#' # Specifically,
#' # There are two sets of values representing two latent classes.
#' set.seed(42)
#' ## number of individuals
#' n <- 10
#' ## time points
#' time <- 5
#' ## dynamic structure
#' p <- 2
#' mu0_1 <- c(0.615, 1.006) # lower starting point, higher growth
#' mu0_2 <- c(1.000, 0.500) # higher starting point, lower growth
#' mu0 <- list(mu0_1, mu0_2)
#' sigma0 <- matrix(
#'   data = c(
#'     1.932,
#'     0.618,
#'     0.618,
#'     0.587
#'   ),
#'   nrow = p
#' )
#' sigma0_l <- list(t(chol(sigma0)))
#' ## measurement model
#' k <- 1
#' theta <- 0.50
#' theta_l <- list(sqrt(theta))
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
#' kappa <- list(
#'   diag(x = 0.10, nrow = k, ncol = j)
#' )
#'
#' # Type 0 --------------------------------------------------------------------
#' ssm <- SimSSMLinGrowthIVary(
#'   n = n,
#'   time = time,
#'   mu0 = mu0,
#'   sigma0_l = sigma0_l,
#'   theta_l = theta_l,
#'   type = 0
#' )
#'
#' plot(ssm)
#'
#' # Type 1 --------------------------------------------------------------------
#' ssm <- SimSSMLinGrowthIVary(
#'   n = n,
#'   time = time,
#'   mu0 = mu0,
#'   sigma0_l = sigma0_l,
#'   theta_l = theta_l,
#'   type = 1,
#'   x = x,
#'   gamma = gamma
#' )
#'
#' plot(ssm)
#'
#' # Type 2 --------------------------------------------------------------------
#' ssm <- SimSSMLinGrowthIVary(
#'   n = n,
#'   time = time,
#'   mu0 = mu0,
#'   sigma0_l = sigma0_l,
#'   theta_l = theta_l,
#'   type = 2,
#'   x = x,
#'   gamma = gamma,
#'   kappa = kappa
#' )
#'
#' plot(ssm)
#'
#' @family Growth Curve Model Functions
#' @keywords simStateSpace sim growth
#' @export
#' @family Growth Curve Model Functions
#' @keywords simStateSpace sim growth
#' @export
SimSSMLinGrowthIVary <- function(n,
                                 time,
                                 mu0,
                                 sigma0_l,
                                 theta_l,
                                 type = 0,
                                 x = NULL,
                                 gamma = NULL,
                                 kappa = NULL) {
  p <- 2
  k <- 1
  stopifnot(
    length(x = mu0[[1]]) == p,
    dim(x = sigma0_l[[1]]) == c(p, p)
  )
  theta_l <- lapply(
    X = theta_l,
    FUN = as.matrix
  )
  stopifnot(
    dim(x = theta_l[[1]]) == c(k, k)
  )
  covariates <- FALSE
  if (type > 0) {
    covariates <- TRUE
  }
  alpha <- list(
    rep(x = 0, times = p)
  )
  beta <- list(
    matrix(
      data = c(1, 0, 1, 1),
      nrow = p
    )
  )
  psi_l <- list(
    matrix(
      data = 0,
      nrow = p,
      ncol = p
    )
  )
  nu <- list(
    rep(x = 0, times = k)
  )
  lambda <- list(
    matrix(
      data = c(1, 0),
      nrow = k
    )
  )
  call <- match.call()
  args <- list(
    n = n,
    time = time,
    mu0 = mu0,
    sigma0_l = sigma0_l,
    alpha = alpha,
    beta = beta,
    psi_l = psi_l,
    nu = nu,
    lambda = lambda,
    theta_l = theta_l,
    type = type,
    x = x,
    gamma = gamma,
    kappa = kappa
  )
  model <- list(
    model = "lingrowth",
    covariates = covariates,
    fixed = FALSE,
    vary_i = TRUE
  )
  fun <- "SimSSMLinGrowthIVary"
  .CheckSimulation(
    n = n,
    time = time,
    delta_t = 1.0,
    par = list(
      mu0 = mu0,
      sigma0_l = sigma0_l,
      alpha = alpha,
      beta = beta,
      psi_l = psi_l,
      nu = nu,
      lambda = lambda,
      theta_l = theta_l
    ),
    type = type,
    types = 0:2,
    x = x,
    gamma = gamma,
    kappa = kappa,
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
    nu = nu,
    lambda = lambda,
    theta_l = theta_l,
    type = type,
    x = x,
    gamma = gamma,
    kappa = kappa,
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
