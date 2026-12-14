#' lavaan Syntax for a List of Arguments
#'
#' The body of [SSM2Lavaan()] for a list of the arguments of
#' [SimSSMFixed()]:
#' the state space model unrolled over `time` occasions.
#' The states `eta<j>_<t>` are latent variables;
#' the states at the first occasion have the mean vector `mu0`
#' and the covariance matrix `sigma0`,
#' and the states at every later occasion
#' are regressed on the states at the occasion before.
#' A state without a nonzero or free loading
#' has the loading `0` on the first observed variable,
#' so that `lavaan` defines it.
#'
#' @param x List of the arguments of [SimSSMFixed()].
#' @inheritParams SSM2Lavaan
#'
#' @return Returns a character vector, one element per line.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .LavaanList(
#'   x = list(
#'     mu0 = 0, sigma0_l = 1, alpha = 0, beta = 0.5, psi_l = 1,
#'     nu = 0, lambda = 1, theta_l = 0.5
#'   ),
#'   fixed = "lambda",
#'   time = 3,
#'   first = 0,
#'   psi_equal = TRUE
#' )
#'
#' @noRd
.LavaanList <- function(x,
                        fixed,
                        time,
                        first,
                        psi_equal) {
  spec <- .FitSpecList(x = x, fixed = fixed)
  k <- nrow(x = spec$lambda$values)
  p <- ncol(x = spec$lambda$values)
  waves <- first + seq_len(length.out = time) - 1
  Eta <- function(wave) {
    paste0("eta", seq_len(length.out = p), "_", wave)
  }
  Y <- function(wave) {
    paste0("y", seq_len(length.out = k), "_", wave)
  }
  Each <- function(index, fun) {
    unlist(x = lapply(X = index, FUN = fun))
  }
  # the terms of `par[i, ]` (or `par[, j]`) that are free or nonzero
  Terms <- function(par, i, j, rhs) {
    keep <- !is.na(x = par$labels[i, j]) | par$values[i, j] != 0
    index <- which(x = keep)
    vapply(
      X = index,
      FUN = function(m) {
        if (length(x = i) == 1) {
          .LavaanTerm(par = par, i = i, j = j[m], rhs = rhs[m])
        } else {
          .LavaanTerm(par = par, i = i[m], j = j, rhs = rhs[m])
        }
      },
      FUN.VALUE = character(length = 1)
    )
  }
  Intercepts <- function(par, names) {
    paste0(
      names,
      " ~ ",
      vapply(
        X = seq_along(along.with = names),
        FUN = function(i) {
          .LavaanTerm(par = par, i = i, j = 1, rhs = "1")
        },
        FUN.VALUE = character(length = 1)
      )
    )
  }
  rows <- seq_len(length.out = k)
  cols <- seq_len(length.out = p)
  measurement <- Each(
    index = waves,
    fun = function(t) {
      y <- Y(wave = t)
      eta <- Eta(wave = t)
      vapply(
        X = cols,
        FUN = function(j) {
          terms <- Terms(par = spec$lambda, i = rows, j = j, rhs = y)
          if (length(x = terms) == 0) {
            terms <- paste0("0 * ", y[1])
          }
          paste0(eta[j], " =~ ", paste(terms, collapse = " + "))
        },
        FUN.VALUE = character(length = 1)
      )
    }
  )
  dynamics <- Each(
    index = waves[-1],
    fun = function(t) {
      eta <- Eta(wave = t)
      before <- Eta(wave = t - 1)
      regressions <- Each(
        index = cols,
        fun = function(i) {
          terms <- Terms(par = spec$beta, i = i, j = cols, rhs = before)
          if (length(x = terms) > 0) {
            paste0(eta[i], " ~\n  ", paste(terms, collapse = " +\n  "))
          }
        }
      )
      c(
        regressions,
        Intercepts(par = spec$alpha, names = eta),
        .LavaanCov(
          par = spec$psi,
          vars = eta,
          suffix = if (psi_equal) {
            ""
          } else {
            paste0("_t", t)
          }
        )
      )
    }
  )
  start <- Eta(wave = first)
  c(
    "# measurement model",
    measurement,
    "# first occasion",
    Intercepts(par = spec$mu0, names = start),
    .LavaanCov(par = spec$sigma0, vars = start),
    "# dynamics: intercepts, lagged effects, and process noise",
    dynamics,
    "# intercepts and measurement error",
    Each(
      index = waves,
      fun = function(t) {
        y <- Y(wave = t)
        c(
          Intercepts(par = spec$nu, names = y),
          .LavaanCov(par = spec$theta, vars = y)
        )
      }
    )
  )
}
