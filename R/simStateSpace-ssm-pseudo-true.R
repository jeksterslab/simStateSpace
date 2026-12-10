#' Pseudo-True Values of a Fitted Model
#'
#' This function fits a model by normal-theory maximum likelihood
#' to the exact implied moments of a generating model,
#' with no sampling error.
#' The estimates are the pseudo-true values:
#' the values the fitted model's estimates converge to
#' when the data come from the generating model.
#' The function also returns the pulse responses of both models,
#' their difference (the mismatch),
#' and the population fit of the fitted model.
#'
#' @details
#'   The generating model `x` gives the wide-format mean vector
#'   \eqn{\mathbf{m}} and covariance matrix \eqn{\mathbf{S}}
#'   of the observed variables over `time` occasions
#'   ([SSMMomentsWide()]).
#'   The fitted model's parameters \eqn{\boldsymbol{\theta}}
#'   minimize the discrepancy
#'   \deqn{
#'     F \left( \boldsymbol{\theta} \right)
#'     =
#'     \log \left| \boldsymbol{\Sigma} (\boldsymbol{\theta}) \right|
#'     +
#'     \mathrm{tr}
#'     \left( \mathbf{S} \boldsymbol{\Sigma} (\boldsymbol{\theta})^{-1} \right)
#'     -
#'     \log \left| \mathbf{S} \right|
#'     -
#'     p
#'     +
#'     \left(
#'       \mathbf{m} - \boldsymbol{\mu} (\boldsymbol{\theta})
#'     \right)^{\prime}
#'     \boldsymbol{\Sigma} (\boldsymbol{\theta})^{-1}
#'     \left( \mathbf{m} - \boldsymbol{\mu} (\boldsymbol{\theta}) \right),
#'   }
#'   with [stats::nlminb()].
#'   The fitted model is a translator's result (`fit`),
#'   whose arguments are the starting values.
#'   Every nonzero element of a numeric argument is free;
#'   a zero fixes it at zero
#'   (for example, a cross-lagged effect fixed at zero).
#'   So give every parameter to be estimated a nonzero starting value:
#'   a diagonal starting covariance matrix holds the covariances at zero.
#'   Covariance matrices are estimated through their Cholesky factors
#'   (`*_l`), with diagonals bounded at zero,
#'   so that every covariance matrix stays positive semidefinite
#'   (constrained maximum likelihood).
#'   By default (`stationary = FALSE`),
#'   the covariance matrix of the dynamic states at the first occasion
#'   is free (`sigma0_dyn_l`), starting from its stationary value;
#'   with `stationary = TRUE`, it is the stationary covariance matrix
#'   implied by the other parameters.
#'
#'   The population root mean square error of approximation is
#'   \eqn{\sqrt{F^{\ast} / \mathrm{df}}},
#'   and the power of the likelihood ratio test of the fitted model
#'   at sample size \eqn{n} uses the noncentrality \eqn{n F^{\ast}}
#'   (as lavaan's normal likelihood),
#'   where \eqn{F^{\ast}} is the minimum.
#'   The pulse responses ([SSMPulse()]) are compared by variable:
#'   `tau` from the generating model,
#'   `theta_star` from the fitted model,
#'   and `mismatch = theta_star - tau`.
#'   With `std = TRUE`, both are standardized
#'   by the standard deviations of the generating model's dynamic states.
#'
#' @param x Generating model:
#'   the result of a translator such as [RICLPM2SSM()].
#' @param fit Fitted model:
#'   the result of a translator, whose arguments are the starting values.
#' @param time Positive integer.
#'   Number of occasions (at least 2).
#' @param lag Positive integer vector.
#'   Lags of the pulse responses.
#' @param std Logical.
#'   If `TRUE`, standardize the pulse responses.
#' @param stationary Logical.
#'   If `TRUE`, the fitted model's dynamic states start
#'   at their stationary distribution.
#'   If `FALSE` (default), their covariance matrix
#'   at the first occasion is free.
#' @param control List.
#'   Control arguments of [stats::nlminb()].
#'
#' @return Returns an object of class `ssmpseudotrue`,
#'   a list with the elements
#'   - `fit`: the fitted model at the pseudo-true values
#'     (a translator's result);
#'   - `start`: the starting values (`fit$par` as given);
#'   - `discrepancy`: the minimum \eqn{F^{\ast}};
#'   - `npar`: the number of free parameters;
#'   - `df`: degrees of freedom;
#'   - `rmsea`: population root mean square error of approximation;
#'   - `pulse`: data frame of `lag`, `from`, `to`, `tau`,
#'     `theta_star`, and `mismatch`;
#'   - `power`: a function of `n` (sample size) and `alpha`
#'     (significance level, default 0.05)
#'     that returns the power of the likelihood ratio test
#'     of the fitted model;
#'   - `converged`: `TRUE` when [stats::nlminb()] converged (code 0),
#'     or when the minimum discrepancy is below `1e-10`:
#'     \eqn{F^{\ast}} is non-negative,
#'     so a value at zero is the global minimum (an exact fit),
#'     whatever the optimizer's stopping code;
#'   - `optim`: the result of [stats::nlminb()].
#'
#' @examples
#' # RI-CLPM generating model; CLPM fitted
#' x <- RICLPM2SSM(
#'   mu = c(0, 0),
#'   sigma_trait_l = t(chol(matrix(data = c(1, 0.5, 0.5, 1), nrow = 2))),
#'   beta = matrix(data = c(0.5, 0.2, 0.1, 0.5), nrow = 2),
#'   psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
#' )
#' fit <- CLPM2SSM(
#'   mu = c(0.1, 0.1),
#'   beta = matrix(data = c(0.5, 0.2, 0.1, 0.5), nrow = 2),
#'   psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
#' )
#' out <- SSMPseudoTrue(x = x, fit = fit, time = 4)
#' out
#' out$power(n = c(100, 250, 500))
#'
#' @family Population Value Functions
#' @keywords simStateSpace population
#' @export
SSMPseudoTrue <- function(x,
                          fit,
                          time,
                          lag = 1:3,
                          std = FALSE,
                          stationary = FALSE,
                          control = list()) {
  stopifnot(
    "`x` must be the result of a translator." = inherits(
      x = x,
      what = "ssmmodel"
    ),
    "`fit` must be the result of a translator." = inherits(
      x = fit,
      what = "ssmmodel"
    ),
    "`stationary` must be `TRUE` or `FALSE`." = isTRUE(x = stationary) ||
      isFALSE(x = stationary),
    "`x` and `fit` must have the same number of observed variables." =
      nrow(x = as.matrix(x = x$lambda)) == nrow(x = as.matrix(x = fit$lambda))
  )
  target <- SSMMomentsWide(
    x = x,
    time = time
  )
  translator <- .Translator(model = fit$model)
  par <- fit$par
  if (!stationary && "sigma0_dyn_l" %in% names(x = formals(fun = translator))) {
    if (is.null(x = par$sigma0_dyn_l)) {
      dyn <- grep(
        pattern = "^(trait|level|slope)_",
        x = fit$states,
        invert = TRUE
      )
      par$sigma0_dyn_l <- .CholPSD(
        x = tcrossprod(x = fit$sigma0_l)[dyn, dyn, drop = FALSE]
      )
    }
  }
  if (stationary) {
    par$sigma0_dyn_l <- NULL
  }
  free <- .FreePar(par = par)
  Unpack <- function(theta) {
    out <- par
    for (i in seq_along(along.with = free$where)) {
      name <- free$where[[i]]$name
      out[[name]][free$where[[i]]$index] <- theta[i]
    }
    out
  }
  Objective <- function(theta) {
    ssm <- tryCatch(
      expr = do.call(what = translator, args = Unpack(theta = theta)),
      error = function(e) {
        NULL
      }
    )
    if (is.null(x = ssm)) {
      1e10
    } else {
      implied <- SSMMomentsWide(
        x = ssm,
        time = time
      )
      value <- .MLDiscrepancy(
        mean_s = target$mean,
        cov_s = target$cov,
        mean_m = implied$mean,
        cov_m = implied$cov
      )
      if (is.finite(x = value)) {
        value
      } else {
        1e10
      }
    }
  }
  Gradient <- function(theta) {
    # central differences, one-sided at a bound
    vapply(
      X = seq_along(along.with = theta),
      FUN = function(i) {
        h <- 1e-6 * max(1, abs(x = theta[i]))
        up <- theta
        down <- theta
        up[i] <- theta[i] + h
        down[i] <- max(theta[i] - h, free$lower[i])
        (Objective(theta = up) - Objective(theta = down)) /
          (up[i] - down[i])
      },
      FUN.VALUE = numeric(length = 1)
    )
  }
  control <- utils::modifyList(
    x = list(
      eval.max = 20000,
      iter.max = 10000,
      abs.tol = 1e-20,
      rel.tol = 1e-12
    ),
    val = control
  )
  opt <- stats::nlminb(
    start = free$start,
    objective = Objective,
    gradient = Gradient,
    lower = free$lower,
    control = control
  )
  fitted <- do.call(what = translator, args = Unpack(theta = opt$par))
  p <- length(x = target$mean)
  npar <- length(x = free$start)
  df <- p * (p + 3) / 2 - npar
  discrepancy <- max(opt$objective, 0)
  pulse_x <- SSMPulse(x = x, lag = lag)
  pulse_fit <- SSMPulse(x = fitted, lag = lag)
  ratio <- 1
  if (std) {
    sd_dyn <- sqrt(x = diag(x = tcrossprod(x = x$sigma0_l))[x$dynamic])
    names(x = sd_dyn) <- paste0("y", seq_along(along.with = sd_dyn))
    ratio <- sd_dyn[pulse_x$from] / sd_dyn[pulse_x$to]
  }
  pulse <- data.frame(
    lag = pulse_x$lag,
    from = pulse_x$from,
    to = pulse_x$to,
    tau = pulse_x$effect * ratio,
    theta_star = pulse_fit$effect * ratio
  )
  pulse$mismatch <- pulse$theta_star - pulse$tau
  rownames(x = pulse) <- NULL
  Power <- function(n, alpha = 0.05) {
    if (df <= 0) {
      rep(x = NA_real_, times = length(x = n))
    } else {
      stats::pchisq(
        q = stats::qchisq(p = 1 - alpha, df = df),
        df = df,
        ncp = n * discrepancy,
        lower.tail = FALSE
      )
    }
  }
  out <- list(
    fit = fitted,
    start = fit$par,
    discrepancy = discrepancy,
    npar = npar,
    df = df,
    rmsea = if (df > 0) {
      sqrt(x = discrepancy / df)
    } else {
      NA_real_
    },
    pulse = pulse,
    power = Power,
    converged = .PseudoTrueConverged(
      convergence = opt$convergence,
      discrepancy = discrepancy
    ),
    optim = opt
  )
  class(x = out) <- c(
    "ssmpseudotrue",
    class(x = out)
  )
  out
}
