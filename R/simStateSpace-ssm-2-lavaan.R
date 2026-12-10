#' lavaan Syntax for a Panel Model
#'
#' This function writes the `lavaan` model syntax
#' that fits a panel model to wide-format data.
#' The model is the result of a translator such as [RICLPM2SSM()],
#' whose parameter values are the starting values.
#'
#' @details
#'   Fit the syntax with `lavaan::lavaan()`,
#'   which adds no parameters to those written.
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
#'   With `psi_equal = FALSE`,
#'   the process noise covariance matrix differs across occasions,
#'   and the occasion is added to its labels
#'   (for example, `psi_2_1_t3`).
#'
#'   The continuous-time panel model ([CTPanel2SSM()])
#'   has no `lavaan` form with its own parameters;
#'   use [SSM2OpenMx()] or [SSM2Dynr()].
#'
#' @param x Result of a translator:
#'   [CLPM2SSM()], [RICLPM2SSM()], [STARTS2SSM()], [LCS2SSM()],
#'   [LCMSR2SSM()], or [GCLM2SSM()].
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
#' @return Returns a character string. Print it with [cat()].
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
#' model <- SSM2Lavaan(x = ssm, time = 4)
#' cat(model)
#' # fit <- lavaan::lavaan(
#' #   model = model,
#' #   data = as.data.frame(sim, long = FALSE)
#' # )
#'
#' @family Model Fitting Syntax Functions
#' @keywords simStateSpace syntax
#' @export
SSM2Lavaan <- function(x,
                       time,
                       first = 0,
                       psi_equal = TRUE) {
  .CheckSSM2Lavaan(
    x = x,
    time = time,
    first = first,
    psi_equal = psi_equal
  )
  model <- x$model
  blocks <- .FitBlocks(x = x)
  k <- nrow(x = x$lambda)
  vars <- seq_len(length.out = k)
  waves <- first + seq_len(length.out = time) - 1
  Wave <- function(prefix, wave) {
    paste0(prefix, vars, "_", wave)
  }
  Each <- function(index, fun) {
    unlist(x = lapply(X = index, FUN = fun))
  }
  # a factor with the given loadings on `prefix` at `at`
  Factor <- function(name, loadings, prefix, at) {
    Each(
      index = vars,
      fun = function(i) {
        paste0(
          name,
          i,
          " =~ ",
          paste0(
            loadings,
            " * ",
            prefix,
            i,
            "_",
            at,
            collapse = " + "
          )
        )
      }
    )
  }
  Single <- function(name, prefix, at) {
    Each(
      index = at,
      fun = function(t) {
        paste0(
          Wave(prefix = name, wave = t),
          " =~ 1 * ",
          Wave(prefix = prefix, wave = t)
        )
      }
    )
  }
  Intercepts <- function(par, names) {
    Each(
      index = seq_along(along.with = names),
      fun = function(i) {
        paste0(
          names[i],
          " ~ ",
          .LavaanTerm(par = par, i = i, j = 1, rhs = "1")
        )
      }
    )
  }
  # name of the dynamic states, for example `within_`
  dyn <- sub(pattern = "1$", replacement = "", x = x$states[x$dynamic[1]])
  # what the lagged effects predict, and what has the process noise
  outcome <- dyn
  noise <- dyn
  noise_waves <- waves[-1]
  between <- setdiff(
    x = x$states,
    y = x$states[grepl(
      pattern = paste0("^(", dyn, "|shock_)"),
      x = x$states
    )]
  )
  out <- character(length = 0)
  if (model == "lcmsr") {
    out <- c(
      "# growth factors",
      Factor(name = "level_", loadings = 1, prefix = "y", at = waves),
      Factor(
        name = "slope_",
        loadings = seq_len(length.out = time) - 1,
        prefix = "y",
        at = waves
      )
    )
  } else if (model %in% c("riclpm", "starts", "gclm")) {
    out <- c(
      "# traits",
      Factor(name = "trait_", loadings = 1, prefix = "y", at = waves)
    )
  }
  out <- c(
    out,
    "# dynamic states",
    Single(name = dyn, prefix = "y", at = waves)
  )
  if (model == "lcs") {
    outcome <- "change_"
    noise <- "change_"
    out <- c(
      out,
      "# change: level now = level before + change",
      Single(name = "change_", prefix = dyn, at = waves[-1]),
      Each(
        index = waves[-1],
        fun = function(t) {
          c(
            paste0(
              Wave(prefix = dyn, wave = t),
              " ~ 1 * ",
              Wave(prefix = dyn, wave = t - 1)
            ),
            paste0(
              Wave(prefix = dyn, wave = t),
              " ~~ 0 * ",
              Wave(prefix = dyn, wave = t)
            )
          )
        }
      )
    )
    if (length(x = between) > 0) {
      out <- c(
        out,
        "# constant change",
        Factor(
          name = "slope_",
          loadings = 1,
          prefix = "change_",
          at = waves[-1]
        )
      )
    }
  }
  if (model == "gclm") {
    noise <- "shock_"
    noise_waves <- waves
    out <- c(
      out,
      "# shocks",
      Single(name = "shock_", prefix = dyn, at = waves),
      Each(
        index = waves[-1],
        fun = function(t) {
          paste0(
            Wave(prefix = dyn, wave = t),
            " ~~ 0 * ",
            Wave(prefix = dyn, wave = t)
          )
        }
      )
    )
  }
  # regressions on the previous occasion
  Lagged <- function(t, i, par, prefix) {
    vapply(
      X = vars,
      FUN = function(j) {
        .LavaanTerm(
          par = par,
          i = i,
          j = j,
          rhs = paste0(prefix, j, "_", t - 1)
        )
      },
      FUN.VALUE = character(length = 1)
    )
  }
  out <- c(
    out,
    "# lagged effects",
    Each(
      index = waves[-1],
      fun = function(t) {
        Each(
          index = vars,
          fun = function(i) {
            terms <- Lagged(t = t, i = i, par = blocks$lag, prefix = dyn)
            if (model == "gclm") {
              terms <- c(
                terms,
                Lagged(t = t, i = i, par = blocks$ma, prefix = "shock_")
              )
            }
            paste0(
              outcome,
              i,
              "_",
              t,
              " ~\n  ",
              paste(terms, collapse = " +\n  ")
            )
          }
        )
      }
    ),
    "# process noise",
    Each(
      index = noise_waves,
      fun = function(t) {
        .LavaanCov(
          par = blocks$noise,
          vars = Wave(prefix = noise, wave = t),
          suffix = if (psi_equal) {
            ""
          } else {
            paste0("_t", t)
          }
        )
      }
    )
  )
  start <- Wave(prefix = dyn, wave = first)
  if (model == "lcs") {
    start <- c(start, between)
  }
  out <- c(
    out,
    "# first occasion",
    .LavaanCov(par = blocks$dyn0, vars = start)
  )
  if (!is.null(x = blocks$between)) {
    out <- c(
      out,
      "# covariance matrix of the traits or growth factors",
      .LavaanCov(par = blocks$between, vars = between)
    )
  }
  zero <- .FitPar(
    values = rep(x = 0, times = k),
    name = "nu",
    free = FALSE
  )
  mean_y <- zero
  out <- c(out, "# means")
  if (model == "clpm") {
    mean_y <- blocks$mean
  } else if (model == "lcs") {
    out <- c(out, Intercepts(par = blocks$mean, names = start))
  } else {
    out <- c(out, Intercepts(par = blocks$mean, names = between))
  }
  out <- c(
    out,
    Each(
      index = waves,
      fun = function(t) {
        Intercepts(par = mean_y, names = Wave(prefix = "y", wave = t))
      }
    ),
    "# measurement error",
    Each(
      index = waves,
      fun = function(t) {
        .LavaanCov(
          par = blocks$theta,
          vars = Wave(prefix = "y", wave = t)
        )
      }
    )
  )
  paste0(paste(out, collapse = "\n"), "\n")
}
