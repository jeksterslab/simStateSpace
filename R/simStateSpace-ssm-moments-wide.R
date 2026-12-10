#' Implied Wide-Format Moments of a State Space Model
#'
#' This function returns the exact model-implied mean vector
#' and covariance matrix of the observed variables
#' over `time` occasions (wide format),
#' from the state space parameters
#' (for example, the result of a translator such as [RICLPM2SSM()]).
#'
#' @details
#'   The moments of the states follow the recursions
#'   \deqn{
#'     \mathbb{E} \left( \boldsymbol{\eta}_{t} \right)
#'     =
#'     \boldsymbol{\alpha}_{t}
#'     +
#'     \boldsymbol{\beta}_{t}
#'     \mathbb{E} \left( \boldsymbol{\eta}_{t - 1} \right),
#'     \quad
#'     \mathrm{Cov} \left( \boldsymbol{\eta}_{t} \right)
#'     =
#'     \boldsymbol{\beta}_{t}
#'     \mathrm{Cov} \left( \boldsymbol{\eta}_{t - 1} \right)
#'     \boldsymbol{\beta}_{t}^{\prime}
#'     +
#'     \boldsymbol{\Psi}_{t},
#'   }
#'   starting from \eqn{\boldsymbol{\mu}_{0}} and
#'   \eqn{\boldsymbol{\Sigma}_{0}} at the first occasion,
#'   and
#'   \eqn{
#'     \mathrm{Cov} \left( \boldsymbol{\eta}_{s}, \boldsymbol{\eta}_{t} \right)
#'     =
#'     \boldsymbol{\beta}_{s} \cdots \boldsymbol{\beta}_{t + 1}
#'     \mathrm{Cov} \left( \boldsymbol{\eta}_{t} \right)
#'   }
#'   for \eqn{s > t}.
#'   The observed moments are
#'   \eqn{
#'     \boldsymbol{\nu}
#'     +
#'     \boldsymbol{\Lambda} \mathbb{E}(\boldsymbol{\eta}_{t})
#'   }
#'   and
#'   \eqn{
#'     \boldsymbol{\Lambda}
#'     \mathrm{Cov} \left( \boldsymbol{\eta}_{s}, \boldsymbol{\eta}_{t} \right)
#'     \boldsymbol{\Lambda}^{\prime}
#'   },
#'   plus \eqn{\boldsymbol{\Theta}} when \eqn{s = t}.
#'   With `delta_t = NULL`, the parameters are the same at every occasion.
#'   With a vector `delta_t`, `x` needs the continuous-time form
#'   (element `linsde`, as in [CTPanel2SSM()]),
#'   and each interval is discretized exactly with [LinSDE2SSM()].
#'
#' @param x List with the elements
#'   `mu0`, `sigma0_l`, `alpha`, `beta`, `psi_l`, `nu`, `lambda`,
#'   and `theta_l`,
#'   for example, the result of a translator such as [RICLPM2SSM()].
#' @param time Positive integer.
#'   Number of occasions (at least 2).
#' @param delta_t Numeric vector of length `time - 1` or `NULL`.
#'   Intervals between occasions, for continuous-time models.
#'   `NULL` (default) uses the discrete-time parameters of `x`.
#'
#' @return Returns a list with the elements
#'   - `mean`: Numeric vector of length \eqn{k \times} `time`.
#'   - `cov`: Numeric matrix.
#'
#'   The order is time-major:
#'   `y1_1`, ..., `yk_1`, `y1_2`, ..., where `yj_t`
#'   is variable `j` at occasion `t`.
#'
#' @examples
#' ssm <- RICLPM2SSM(
#'   mu = c(3, 2),
#'   sigma_trait_l = t(chol(matrix(data = c(1, 0.5, 0.5, 1), nrow = 2))),
#'   beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
#'   psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
#' )
#' SSMMomentsWide(x = ssm, time = 3)
#'
#' @family Population Value Functions
#' @keywords simStateSpace population
#' @export
SSMMomentsWide <- function(x,
                           time,
                           delta_t = NULL) {
  stopifnot(
    "`time` must be an integer of at least 2." = is.numeric(x = time) &&
      length(x = time) == 1L && is.finite(x = time) && time >= 2 &&
      time == round(x = time)
  )
  lambda <- as.matrix(x = x$lambda)
  if (is.null(x = delta_t)) {
    steps <- rep(
      x = list(
        list(
          alpha = x$alpha,
          beta = x$beta,
          psi = tcrossprod(x = x$psi_l)
        )
      ),
      times = time - 1
    )
  } else {
    if (is.null(x = x$linsde)) {
      stop("`delta_t` needs the continuous-time form of `x` (`x$linsde`).")
    }
    valid <- is.numeric(x = delta_t) && length(x = delta_t) == time - 1
    valid <- valid && all(is.finite(x = delta_t)) && all(delta_t > 0)
    stopifnot(
      "`delta_t` must have `time - 1` positive values." = valid
    )
    steps <- lapply(
      X = delta_t,
      FUN = function(i) {
        ssm <- .LinSDE2SSM(
          iota = x$linsde$iota,
          phi = x$linsde$phi,
          sigma_l = x$linsde$sigma_l,
          delta_t = i
        )
        list(
          alpha = as.vector(x = ssm$alpha),
          beta = ssm$beta,
          psi = tcrossprod(x = ssm$psi_l)
        )
      }
    )
  }
  .MomentsWide(
    mu0 = x$mu0,
    sigma0 = tcrossprod(x = x$sigma0_l),
    steps = steps,
    nu = x$nu,
    lambda = lambda,
    theta = tcrossprod(x = x$theta_l),
    time = time
  )
}
