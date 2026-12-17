#' OpenMx Code for a State Space Model
#'
#' This function writes the R code
#' that fits a state space model to long-format data with `OpenMx`.
#' The values in `x` are the starting values.
#'
#' @details
#'   The code needs a data frame in long format
#'   with the columns `id`, `time`, `y1`, `y2`, and so on,
#'   sorted by `id` and `time`,
#'   as `as.data.frame()` returns for simulated data.
#'   It creates the model (`model`) and fits it (`fit`).
#'   Run it with `eval(parse(text = code))`,
#'   or write it to a file with [cat()] and edit it.
#'   `OpenMx` is not needed to write the code.
#'
#'   ## Free parameters
#'
#'   For the result of a translator (for example, [RICLPM2SSM()]),
#'   the free parameters and their labels
#'   are those described in [SSM2Lavaan()],
#'   with `phi` and `sigma` for [CTPanel2SSM()].
#'
#'   For a list of the arguments of [SimSSMFixed()]
#'   or [SimSSMLinSDEFixed()],
#'   every nonzero element is free and every zero is fixed,
#'   except in the matrices in `fixed`, which are held at their values.
#'   Covariance matrices are labeled without the `_l`
#'   of their Cholesky factors.
#'   The function does not check that the model is identified.
#'
#'   The elements of the covariance matrices are free without bounds,
#'   so in small samples the estimates can be improper
#'   (for example, a negative variance).
#'
#'   ## Discrete time
#'
#'   All individuals are in one data set.
#'   `OpenMx` predicts each row from the row before,
#'   so on the first row of each individual (`first` is 1)
#'   the transition matrix is zero,
#'   the intercept is the initial mean,
#'   and the noise is the initial covariance matrix.
#'   This starts the Kalman filter again for every individual
#'   and gives the first occasion the initial condition of the model.
#'   Occasions must be equally spaced;
#'   give a missed occasion a row with missing values.
#'
#'   ## Continuous time
#'
#'   Each individual is a group, with time counted
#'   from the individual's first occasion.
#'   `time` must be in the unit of `phi`
#'   (data simulated with [SimSSMFixed()]
#'   from a [CTPanel2SSM()] result count occasions:
#'   multiply `time` by `delta_t`).
#'   Intervals can be irregular.
#'
#' @param x Result of a translator such as [RICLPM2SSM()],
#'   or a list with the arguments of [SimSSMFixed()]
#'   (`mu0`, `sigma0_l`, `alpha`, `beta`, `psi_l`,
#'   `nu`, `lambda`, `theta_l`)
#'   or of [SimSSMLinSDEFixed()]
#'   (`iota`, `phi`, and `sigma_l`
#'   instead of `alpha`, `beta`, and `psi_l`).
#' @param data Character string.
#'   Name of the data frame in the code.
#'   It cannot be a name that the code assigns,
#'   such as `"model"` or `"fit"`.
#' @param fixed Character vector.
#'   Used only when `x` is a list:
#'   names of the vectors and matrices to hold at their values
#'   (covariance matrices without `_l`, for example `"sigma0"`).
#'   The default holds the factor loadings (`"lambda"`).
#'
#' @return Returns a character string. Print it with [cat()].
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @references
#'   Hunter, M. D. (2018).
#'   State space modeling in an open source, modular,
#'   structural equation modeling environment.
#'   *Structural Equation Modeling: A Multidisciplinary Journal*,
#'   *25*(2), 307--324.
#'   \doi{10.1080/10705511.2017.1369354}
#'
#' @examples
#' # a translator's result
#' ssm <- CLPM2SSM(
#'   mu = c(3, 2),
#'   beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
#'   psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
#' )
#' cat(SSM2OpenMx(x = ssm))
#'
#' # a list of state space parameters
#' ssm <- list(
#'   mu0 = 0, sigma0_l = 1, alpha = 0, beta = 0.5, psi_l = 1,
#'   nu = 0, lambda = 1, theta_l = 0.5
#' )
#' code <- SSM2OpenMx(x = ssm, fixed = c("lambda", "sigma0"))
#' # eval(parse(text = code))
#'
#' @family Model Fitting Syntax Functions
#' @keywords simStateSpace syntax
#' @export
SSM2OpenMx <- function(x,
                       data = "data",
                       fixed = "lambda") {
  .CheckDataName(data = data)
  spec <- .FitSpec(x = x, fixed = fixed)
  p <- length(x = spec$states)
  add <- !is.null(x = spec$beta_add)
  ct <- spec$continuous
  # names of the matrices in the code
  a_name <- if (add) {
    "beta_1"
  } else {
    "beta"
  }
  matrices <- c(
    .MxMatrix(par = spec$mu0, name = "mu0"),
    .MxMatrix(par = spec$sigma0, name = "sigma0"),
    .MxMatrix(par = spec$alpha, name = "alpha"),
    .MxMatrix(par = spec$beta, name = a_name),
    if (add) {
      c(
        .MxMatrix(par = spec$beta_add, name = "beta_2"),
        paste0(
          "  OpenMx::mxAlgebra(\n",
          "    expression = beta_1 + beta_2,\n",
          "    name = \"beta\"\n",
          "  )"
        )
      )
    },
    .MxMatrix(par = spec$psi, name = "psi"),
    .MxMatrix(par = spec$nu, name = "nu"),
    .MxMatrix(
      par = spec$lambda,
      name = "lambda",
      dimnames = "list(observed, states)"
    ),
    .MxMatrix(par = spec$theta, name = "theta"),
    paste0(
      "  OpenMx::mxMatrix(\n",
      "    type = \"Unit\",\n",
      "    nrow = 1,\n",
      "    ncol = 1,\n",
      "    name = \"u\"\n",
      "  )"
    )
  )
  head <- c(
    paste0("observed <- ", .CodeNames(x = spec$observed)),
    paste0("states <- ", .CodeNames(x = spec$states)),
    "mx_matrices <- list(",
    paste(matrices, collapse = ",\n"),
    ")"
  )
  if (ct) {
    body <- .MxContinuous(data = data)
  } else {
    body <- .MxDiscrete(data = data, p = p)
  }
  tail <- c(
    "# retries from perturbed starting values only if the first run fails",
    "fit <- OpenMx::mxTryHard(",
    "  model = model,",
    "  extraTries = 5,",
    "  silent = TRUE",
    ")"
  )
  .CheckCodeData(
    code = paste0(paste(c(head, body, tail), collapse = "\n"), "\n"),
    data = data
  )
}
