#' Realized Moments of Random Person-Specific Matrices
#'
#' This function computes the moments of the matrices
#' returned by [SimBetaN()], [SimPhiN()],
#' [SimBetaNCovariate()], [SimPhiNCovariate()],
#' [SimBetaN2()], and [SimPhiN2()]
#' (or any list of matrices of the same dimensions).
#' Screening for stability (redrawing or projecting)
#' changes the distribution of the draws,
#' so the realized moments can differ from the nominal values.
#'
#' @details
#'   For \eqn{n} matrices \eqn{\mathbf{X}_{i}},
#'   the function returns the mean
#'   \eqn{
#'     \bar{\mathbf{X}} = n^{-1} \sum_{i = 1}^{n} \mathbf{X}_{i}
#'   },
#'   the sample covariance matrix of
#'   \eqn{\operatorname{vec} \left( \mathbf{X}_{i} \right)},
#'   and the Monte Carlo standard error of each element of the mean
#'   (the square root of the variance divided by \eqn{n}).
#'   When `x` has the attribute `draws`
#'   (from [SimBetaN()], [SimPhiN()], [SimBetaNCovariate()],
#'   or [SimPhiNCovariate()]),
#'   the rejection rate is
#'   \eqn{1 - n / D},
#'   where \eqn{D} is the total number of draws.
#'   When `x` has the attribute `projected`
#'   (from [SimBetaN2()] or [SimPhiN2()]),
#'   the projection rate is the proportion of projected draws.
#'
#'   To report the realized truth of a simulation study,
#'   draw a large `n` (for example, `1e5`) once,
#'   with the settings of the study,
#'   independent of the replications.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inherit SimSSMFixed references
#'
#' @param x List of numeric matrices of the same dimensions,
#'   for example, the output of [SimBetaN()].
#'
#' @return Returns an object of class `realizedmoments`,
#'   a list with the following elements:
#'   \describe{
#'     \item{mean}{Matrix of the means of the elements.}
#'     \item{vcov}{Covariance matrix of the vectorized matrices.}
#'     \item{se_mean}{Matrix of the Monte Carlo standard errors
#'       of the means.}
#'     \item{n}{Number of matrices.}
#'     \item{draws}{Total number of draws,
#'       or `NA` without the attribute `draws`.}
#'     \item{rejection_rate}{Proportion of draws rejected,
#'       or `NA` without the attribute `draws`.}
#'     \item{projection_rate}{Proportion of draws projected,
#'       or `NA` without the attribute `projected`.}
#'   }
#'
#' @examples
#' set.seed(42)
#' beta <- matrix(
#'   data = c(0.7, 0.0, 0.0, 0.6),
#'   nrow = 2
#' )
#' vcov_beta_vec_l <- t(chol(0.04 * diag(4)))
#' # redraw until stationary
#' x <- SimBetaN(
#'   n = 1000,
#'   beta = beta,
#'   vcov_beta_vec_l = vcov_beta_vec_l
#' )
#' RealizedMoments(x = x)
#' # project onto the stable set
#' x <- SimBetaN2(
#'   n = 1000,
#'   beta = beta,
#'   vcov_beta_vec_l = vcov_beta_vec_l
#' )
#' RealizedMoments(x = x)
#'
#' @family State Space Model Functions
#' @keywords simStateSpace ssm
#' @export
RealizedMoments <- function(x) {
  .CheckRealizedMoments(x = x)
  n <- length(x = x)
  dims <- dim(x = x[[1]])
  vec <- do.call(
    what = "rbind",
    args = lapply(
      X = x,
      FUN = as.vector
    )
  )
  means <- colMeans(x = vec)
  if (n > 1) {
    vcov <- stats::cov(x = vec)
  } else {
    vcov <- matrix(
      data = NA_real_,
      nrow = length(x = means),
      ncol = length(x = means)
    )
  }
  se_mean <- sqrt(x = diag(x = vcov) / n)
  draws <- attr(x = x, which = "draws")
  projected <- attr(x = x, which = "projected")
  total_draws <- NA_real_
  rejection_rate <- NA_real_
  projection_rate <- NA_real_
  if (!is.null(x = draws)) {
    total_draws <- sum(draws)
    rejection_rate <- 1 - n / total_draws
  }
  if (!is.null(x = projected)) {
    projection_rate <- mean(x = projected)
  }
  out <- list(
    mean = matrix(
      data = means,
      nrow = dims[1],
      ncol = dims[2]
    ),
    vcov = vcov,
    se_mean = matrix(
      data = se_mean,
      nrow = dims[1],
      ncol = dims[2]
    ),
    n = n,
    draws = total_draws,
    rejection_rate = rejection_rate,
    projection_rate = projection_rate
  )
  class(x = out) <- c(
    "realizedmoments",
    class(x = out)
  )
  out
}
