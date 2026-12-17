#' dynr Code for a State Space Model
#'
#' This function writes the R code
#' that fits a state space model to long-format data with `dynr`.
#' The values in `x` are the starting values.
#'
#' @details
#'   The code needs a data frame in long format
#'   with the columns `id`, `time`, `y1`, `y2`, and so on,
#'   as `as.data.frame()` returns for simulated data.
#'   It creates the model (`model`) and fits it (`fit`).
#'   Run it with `eval(parse(text = code))`,
#'   or write it to a file with [cat()] and edit it.
#'   `dynr` is not needed to write the code;
#'   to run it, `dynr` needs a C compiler
#'   and the GNU Scientific Library.
#'   The C file of the model goes to the temporary folder.
#'   `dynr.cook()` stops with "cannot open the connection"
#'   when the name of a folder in the path of that file ends in "c";
#'   restart R to get a new temporary folder.
#'
#'   The free parameters and their labels
#'   are those described in [SSM2OpenMx()].
#'   In continuous time, `time` must be in the unit of `phi`,
#'   and the intervals can be irregular;
#'   `dynr` solves the differential equations numerically.
#'   In discrete time, occasions must be equally spaced.
#'
#'   For the general cross-lagged model ([GCLM2SSM()]),
#'   the parameters are the elements of `psi_l`,
#'   the Cholesky factor of `psi`:
#'   the shocks have unit variances,
#'   and `psi_l` is in the loadings and in the dynamic equations.
#'   The process noise covariance matrix of this model
#'   is also part of the initial covariance matrix,
#'   and `dynr` reports wrong estimates of a covariance matrix
#'   that is used in both places.
#'   The code computes `psi` from the estimates after the fit.
#'
#'   A process noise or measurement error variance
#'   fixed at 1 is written as 1.00000001:
#'   `dynr` does not evaluate the model correctly
#'   when the fixed variance is exactly 1.
#'
#' @inheritParams SSM2OpenMx
#' @inherit SSM2OpenMx return
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @references
#'   Ou, L., Hunter, M. D., & Chow, S.-M. (2019).
#'   What's for dynr: A package for linear and nonlinear
#'   dynamic modeling in R.
#'   *The R Journal*, *11*(1), 91--111.
#'   \doi{10.32614/RJ-2019-012}
#'
#' @examples
#' ssm <- CLPM2SSM(
#'   mu = c(3, 2),
#'   beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
#'   psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
#' )
#' cat(SSM2Dynr(x = ssm))
#' # eval(parse(text = SSM2Dynr(x = ssm)))
#'
#' @family Model Fitting Syntax Functions
#' @keywords simStateSpace syntax
#' @export
SSM2Dynr <- function(x,
                     data = "data",
                     fixed = "lambda") {
  .CheckDataName(data = data)
  spec <- .FitSpec(x = x, fixed = fixed)
  gclm <- inherits(x = x, what = "gclm")
  if (gclm) {
    spec <- .DynrGCLM(spec = spec, x = x)
  }
  # dynr keeps log variances and sets only the nonzero ones again on each
  # occasion, so a variance fixed at 1 (log 0) goes wrong
  NotOne <- function(par) {
    one <- is.na(x = par$labels) & par$values == 1 &
      row(x = par$values) == col(x = par$values)
    par$values[one] <- 1 + 1e-8
    par
  }
  # `values.<name>` and `params.<name>`
  Pair <- function(par, name) {
    values <- par$values
    values[] <- .CodeNum(values = par$values, labels = par$labels)
    params <- par$labels
    params[is.na(x = params)] <- "fixed"
    params[] <- paste0("\"", params, "\"")
    c(
      paste0("  values.", name, " = ", .CodeMatrix(x = values)),
      paste0("  params.", name, " = ", .CodeMatrix(x = params))
    )
  }
  Call <- function(object, fun, args) {
    c(
      paste0(object, " <- dynr::", fun, "("),
      paste(args, collapse = ",\n"),
      ")"
    )
  }
  # starting values of the parameters in the formulas
  parts <- spec[c("alpha", "beta", "beta_add", "psi_l")]
  labels <- unlist(x = lapply(X = parts, FUN = `[[`, "labels"))
  values <- unlist(x = lapply(X = parts, FUN = `[[`, "values"))
  keep <- !is.na(x = labels) & !duplicated(x = labels)
  formulas <- spec$formulas
  if (is.null(x = formulas)) {
    formulas <- vapply(
      X = seq_along(along.with = spec$states),
      FUN = function(i) {
        .DynrFormula(spec = spec, i = i)
      },
      FUN.VALUE = character(length = 1)
    )
  }
  dynamics <- paste0(
    "  formula = list(\n",
    paste0("    ", formulas, collapse = ",\n"),
    "\n  )"
  )
  if (any(keep)) {
    dynamics <- c(
      dynamics,
      paste0(
        "  startval = c(\n",
        paste0(
          "    ",
          labels[keep],
          " = ",
          .CodeNum(values = values[keep], labels = labels[keep]),
          collapse = ",\n"
        ),
        "\n  )"
      )
    )
  }
  measurement <- Pair(par = spec$lambda, name = "load")
  if (any(!is.na(x = spec$nu$labels)) || any(spec$nu$values != 0)) {
    measurement <- c(measurement, Pair(par = spec$nu, name = "int"))
  }
  out <- c(
    Call(
      object = "dynr_data",
      fun = "dynr.data",
      args = c(
        paste0("  dataframe = ", data),
        "  id = \"id\"",
        "  time = \"time\"",
        paste0("  observed = ", .CodeNames(x = spec$observed))
      )
    ),
    Call(
      object = "dynr_initial",
      fun = "prep.initial",
      args = c(
        Pair(par = spec$mu0, name = "inistate"),
        Pair(par = spec$sigma0, name = "inicov")
      )
    ),
    Call(
      object = "dynr_measurement",
      fun = "prep.measurement",
      args = c(
        measurement,
        paste0("  state.names = ", .CodeNames(x = spec$states)),
        paste0("  obs.names = ", .CodeNames(x = spec$observed))
      )
    ),
    Call(
      object = "dynr_dynamics",
      fun = "prep.formulaDynamics",
      args = c(
        dynamics,
        paste0("  isContinuousTime = ", spec$continuous)
      )
    ),
    Call(
      object = "dynr_noise",
      fun = "prep.noise",
      args = c(
        Pair(par = NotOne(par = spec$psi), name = "latent"),
        Pair(par = NotOne(par = spec$theta), name = "observed")
      )
    ),
    Call(
      object = "model",
      fun = "dynr.model",
      args = c(
        "  data = dynr_data",
        "  initial = dynr_initial",
        "  measurement = dynr_measurement",
        "  dynamics = dynr_dynamics",
        "  noise = dynr_noise",
        "  outfile = tempfile(fileext = \".c\")"
      )
    ),
    Call(
      object = "fit",
      fun = "dynr.cook",
      args = c(
        "  model",
        "  verbose = FALSE"
      )
    )
  )
  if (gclm) {
    elements <- spec$psi_l$labels
    elements[] <- ifelse(
      test = is.na(x = spec$psi_l$labels),
      yes = .CodeNum(values = spec$psi_l$values),
      no = paste0("est[[\"", spec$psi_l$labels, "\"]]")
    )
    out <- c(
      out,
      "# covariance matrix of the shocks",
      "est <- coef(fit)",
      paste0("psi_l <- ", .CodeMatrix(x = elements, indent = 0)),
      "psi <- tcrossprod(psi_l)"
    )
  }
  .CheckCodeData(
    code = paste0(paste(out, collapse = "\n"), "\n"),
    data = data
  )
}
