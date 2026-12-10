#' State Space Matrices with Labels from a Translator's Model
#'
#' The matrices of the model with the translator's parameter names.
#' Two models are written in an equivalent form
#' with one parameter per label:
#' the CLPM as deviations from the means (`nu = mu`),
#' and the GCLM with the predictable part of the within-person
#' component and the shock as states.
#'
#' @param x Object of class `ssmmodel`.
#'
#' @return See `.FitSpec()`, without `observed`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .FitSpecModel(x = CLPM2SSM(mu = 1, beta = 0.5, psi_l = 1))
#'
#' @noRd
.FitSpecModel <- function(x) {
  blocks <- .FitBlocks(x = x)
  k <- nrow(x = x$lambda)
  p <- ncol(x = x$lambda)
  dyn <- x$dynamic
  one <- seq_len(length.out = k)
  zero <- matrix(data = 0, nrow = p, ncol = p)
  Block <- function(par, row, col = row) {
    list(par = par, row = row, col = col)
  }
  states <- x$states
  mean_y <- .FitBind(values = matrix(data = 0, nrow = k, ncol = 1))
  mean_eta <- .FitBind(values = matrix(data = 0, nrow = p, ncol = 1))
  start <- list(Block(par = blocks$dyn0, row = dyn))
  beta <- x$beta
  lambda <- x$lambda
  lag <- list(Block(par = blocks$lag, row = dyn))
  noise <- dyn
  beta_add <- NULL
  if (x$model == "clpm") {
    mean_y <- blocks$mean
  } else {
    mean_eta$values[seq_along(along.with = blocks$mean$values), 1] <-
      blocks$mean$values
    mean_eta$labels[seq_along(along.with = blocks$mean$labels), 1] <-
      blocks$mean$labels
  }
  if (!is.null(x = blocks$between)) {
    between <- seq_len(length.out = nrow(x = blocks$between$values))
    start <- c(
      start,
      list(Block(par = blocks$between, row = between))
    )
  }
  if (x$model == "lcs") {
    # beta = (fixed ones) + b
    start <- list(
      Block(par = blocks$dyn0, row = seq_len(length.out = p))
    )
    beta[one, one] <- diag(x = k)
    lag <- list()
    beta_add <- .FitBind(
      values = zero,
      blocks = list(Block(par = blocks$lag, row = one))
    )
  }
  if (x$model == "ctpanel") {
    beta <- x$linsde$phi
  }
  if (x$model == "gclm") {
    # predictable part: pred_t = beta pred_{t - 1}
    #   + (beta + m) shock_{t - 1}; within_t = pred_t + shock_t
    shock <- dyn + k
    states[dyn] <- .StateNames(prefix = "pred", k = k)
    start <- c(start, list(Block(par = blocks$noise, row = shock)))
    lag <- c(
      lag,
      list(Block(par = blocks$lag, row = dyn, col = shock))
    )
    beta_add <- .FitBind(
      values = zero,
      blocks = list(Block(par = blocks$ma, row = dyn, col = shock))
    )
    lambda[one, shock] <- diag(x = k)
    noise <- shock
  }
  list(
    mu0 = mean_eta,
    sigma0 = .FitBind(values = zero, blocks = start),
    alpha = .FitBind(values = matrix(data = 0, nrow = p, ncol = 1)),
    beta = .FitBind(values = beta, blocks = lag),
    beta_add = beta_add,
    psi = .FitBind(
      values = zero,
      blocks = list(Block(par = blocks$noise, row = noise))
    ),
    nu = mean_y,
    lambda = .FitBind(values = lambda),
    theta = blocks$theta,
    states = states,
    continuous = x$model == "ctpanel"
  )
}
