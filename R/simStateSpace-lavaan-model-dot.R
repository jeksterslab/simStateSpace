#' lavaan Syntax for a Translator's Result
#'
#' The body of [SSM2Lavaan()] for the result of a translator:
#' the panel model with its traits, growth factors, or change scores.
#'
#' @param x Result of a translator other than [CTPanel2SSM()].
#' @inheritParams SSM2Lavaan
#'
#' @return Returns a character vector, one element per line.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .LavaanModel(
#'   x = CLPM2SSM(mu = 1, beta = 0.5, psi_l = 1),
#'   time = 2,
#'   first = 0,
#'   psi_equal = TRUE
#' )
#'
#' @noRd
.LavaanModel <- function(x,
                         time,
                         first,
                         psi_equal) {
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
  out
}
