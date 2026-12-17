#' lavaan Code for a State Space or Panel Model
#'
#' This function writes the R code
#' that fits a state space or panel model to wide-format data with `lavaan`.
#' The values in `x` are the starting values.
#'
#' @details
#'   The code needs a data frame in wide format
#'   with the columns `y1_0`, `y2_0`, ..., `y1_1`, and so on,
#'   as `as.data.frame(long = FALSE)` returns for simulated data
#'   (see `first`).
#'   It creates the model syntax (`model`) and fits it (`fit`)
#'   with `lavaan::lavaan()`, which adds no parameters to those written,
#'   by full information maximum likelihood (`missing = "ml"`),
#'   so that missing values are handled as in [SSM2OpenMx()] and [SSM2Dynr()].
#'   Run it with `eval(parse(text = code))`,
#'   or write it to a file with [cat()] and edit it.
#'   `lavaan` is not needed to write the code.
#'
#'   With `psi_equal = FALSE`,
#'   the process noise covariance matrix differs across occasions,
#'   and the occasion is added to its labels
#'   (for example, `psi_2_1_t3`).
#'
#'   ## Translators
#'   Labels are the names of the translator's arguments
#'   with the row and column
#'   (for example, `beta_2_1` is the effect of variable 1 on variable 2).
#'   Covariance matrices are labeled without the `_l`
#'   of their Cholesky factors
#'   (for example, `psi_2_1` is an element of `psi`, not of `psi_l`).
#'   A label used on several occasions is one parameter.
#'
#'   The free parameters come from the model:
#'   means, lagged effects, and covariance matrices are free
#'   even where the starting value is zero.
#'   (This differs from [SSMPseudoTrue()],
#'   where a zero starting value fixes the parameter.)
#'   A zero variance is fixed at zero, with its covariances,
#'   and so is a zero covariance of the measurement errors.
#'   For example, the RI-CLPM has no measurement error
#'   unless `theta_l` is given.
#'   The covariance matrix of the dynamic states at the first occasion
#'   is free (`sigma0_dyn`);
#'   it is not constrained to the stationary covariance matrix.
#'   In the general cross-lagged model,
#'   the first shock has the covariance matrix `psi`,
#'   and `sigma0_pred` is the covariance matrix of the rest
#'   of the within-person components at the first occasion.
#'
#'   ## Lists of state space parameters
#'   For a list of the arguments of [SimSSMFixed()],
#'   the state space model is unrolled over `time` occasions:
#'   the states `eta1_0`, `eta2_0`, and so on are latent variables,
#'   the states at the first occasion
#'   have the mean vector `mu0` and the covariance matrix `sigma0`,
#'   and the states at every later occasion
#'   are regressed on the states at the occasion before,
#'   with the intercepts `alpha` and the process noise covariance `psi`.
#'   The free parameters and their labels are those of [SSM2OpenMx()]:
#'   every nonzero element is free and every zero is fixed,
#'   except in the matrices in `fixed`.
#'   A state without a nonzero or free loading
#'   is defined with the loading `0` on the first observed variable.
#'   Occasions must be equally spaced.
#'   ## Continuous time
#'   A continuous-time model
#'   (a [CTPanel2SSM()] result
#'   or a list of the arguments of [SimSSMLinSDEFixed()])
#'   has no `lavaan` form with its own parameters;
#'   use [SSM2OpenMx()] or [SSM2Dynr()].
#'
#' @param x Result of a translator:
#'   [CLPM2SSM()], [RICLPM2SSM()], [STARTS2SSM()], [LCS2SSM()],
#'   [LCMSR2SSM()], or [GCLM2SSM()];
#'   or a list with the arguments of [SimSSMFixed()]
#'   (`mu0`, `sigma0_l`, `alpha`, `beta`, `psi_l`,
#'   `nu`, `lambda`, `theta_l`).
#' @inheritParams SSM2OpenMx
#' @param time Positive integer.
#'   Number of occasions (at least 2).
#' @param first Nonnegative integer.
#'   Number of the first occasion in the variable names.
#'   The default, `0`, gives `y1_0`, `y1_1`, and so on,
#'   the names in `as.data.frame(sim, long = FALSE)`;
#'   `1` gives the names in [SSMMomentsWide()].
#' @param psi_equal Logical.
#'   If `TRUE` (default), the process noise covariance matrix
#'   is the same on every occasion, as in the state space model.
#'   If `FALSE`, it is free on every occasion.
#'
#' @inherit SSM2OpenMx return
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @references
#'   Rosseel, Y. (2012).
#'   lavaan: An R package for structural equation modeling.
#'   *Journal of Statistical Software*, *48*(2), 1--36.
#'   \doi{10.18637/jss.v048.i02}
#'
#' @examples
#' ssm <- RICLPM2SSM(
#'   mu = c(3, 2),
#'   sigma_trait_l = t(chol(matrix(data = c(1, 0.5, 0.5, 1), nrow = 2))),
#'   beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
#'   psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
#' )
#' cat(SSM2Lavaan(x = ssm, time = 4))
#'
#' # a list of state space parameters
#' ssm <- list(
#'   mu0 = 0, sigma0_l = 1, alpha = 0, beta = 0.5, psi_l = 1,
#'   nu = 0, lambda = 1, theta_l = 0.5
#' )
#' code <- SSM2Lavaan(x = ssm, time = 5)
#' # data <- as.data.frame(sim, long = FALSE)
#' # eval(parse(text = code))
#'
#' @family Model Fitting Syntax Functions
#' @keywords simStateSpace syntax
#' @export
SSM2Lavaan <- function(x,
                       data = "data",
                       fixed = "lambda",
                       time,
                       first = 0,
                       psi_equal = TRUE) {
  .CheckSSM2Lavaan(
    x = x,
    data = data,
    fixed = fixed,
    time = time,
    first = first,
    psi_equal = psi_equal
  )
  if (inherits(x = x, what = "ssmmodel")) {
    syntax <- .LavaanModel(
      x = x,
      time = time,
      first = first,
      psi_equal = psi_equal
    )
  } else {
    syntax <- .LavaanList(
      x = x,
      fixed = fixed,
      time = time,
      first = first,
      psi_equal = psi_equal
    )
  }
  out <- c(
    "model <- \"",
    syntax,
    "\"",
    "# full information maximum likelihood",
    "fit <- lavaan::lavaan(",
    "  model = model,",
    paste0("  data = ", data, ","),
    "  missing = \"ml\"",
    ")"
  )
  .CheckCodeData(
    code = paste0(paste(out, collapse = "\n"), "\n"),
    data = data
  )
}
