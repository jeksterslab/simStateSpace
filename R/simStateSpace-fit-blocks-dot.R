#' Parameter Blocks of a Translator's Model
#'
#' The free and fixed parameters of a translator's result,
#' with the translator's parameter names as labels.
#' The free elements come from the model, not from the values:
#' a zero lagged effect, mean, or covariance is free.
#' Covariance elements of a zero variance are fixed,
#' and so are zero covariances of the measurement errors.
#'
#' @param x Object of class `ssmmodel`.
#'
#' @return Returns a list of results of `.FitPar()`:
#'   `mean`, `between` (traits or growth factors), `dyn0`
#'   (dynamic states at the first occasion), `lag`, `ma` (GCLM),
#'   `noise`, and `theta`; those a model does not have are `NULL`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .FitBlocks(x = CLPM2SSM(mu = 1, beta = 0.5, psi_l = 1))
#'
#' @noRd
.FitBlocks <- function(x) {
  par <- x$par
  sigma0 <- tcrossprod(x = x$sigma0_l)
  theta <- tcrossprod(x = x$theta_l)
  out <- list(
    theta = .FitPar(
      values = theta,
      name = "theta",
      free = theta != 0,
      cov = TRUE
    )
  )
  if (x$model == "lcs") {
    out$mean <- .FitPar(values = par$mu0, name = "mu0")
    out$dyn0 <- .FitPar(values = sigma0, name = "sigma0", cov = TRUE)
    out$lag <- .FitPar(values = par$b, name = "b")
  } else {
    mean_name <- "mu"
    between_name <- "sigma_trait"
    between <- par$sigma_trait_l
    lag_name <- "beta"
    if (x$model == "lcmsr") {
      mean_name <- "mu_growth"
      between_name <- "sigma_growth"
      between <- par$sigma_growth_l
    }
    if (x$model == "ctpanel") {
      lag_name <- "phi"
    }
    out$mean <- .FitPar(values = par[[mean_name]], name = mean_name)
    if (!is.null(x = between)) {
      out$between <- .FitPar(
        values = tcrossprod(x = as.matrix(x = between)),
        name = between_name,
        cov = TRUE
      )
    }
    out$lag <- .FitPar(
      values = as.matrix(x = par[[lag_name]]),
      name = lag_name
    )
    dyn0 <- sigma0[x$dynamic, x$dynamic, drop = FALSE]
    dyn0_name <- "sigma0_dyn"
    if (x$model == "gclm") {
      # the first shock has covariance `psi`, as every other shock;
      # the rest of the within-person component is free
      out$ma <- .FitPar(values = as.matrix(x = par$m), name = "m")
      dyn0 <- dyn0 - tcrossprod(x = as.matrix(x = par$psi_l))
      dyn0_name <- "sigma0_pred"
      if (
        min(
          eigen(x = dyn0, symmetric = TRUE, only.values = TRUE)$values
        ) < -1e-8
      ) {
        stop(
          paste0(
            "The covariance matrix of the within-person components",
            " at the first occasion must be at least `psi`."
          )
        )
      }
      .CheckGCLMShock(x = x, sigma0 = sigma0)
    }
    out$dyn0 <- .FitPar(values = dyn0, name = dyn0_name, cov = TRUE)
  }
  noise_name <- "psi"
  if (x$model == "ctpanel") {
    noise_name <- "sigma"
  }
  out$noise <- .FitPar(
    values = tcrossprod(
      x = as.matrix(x = par[[paste0(noise_name, "_l")]])
    ),
    name = noise_name,
    cov = TRUE
  )
  out
}
