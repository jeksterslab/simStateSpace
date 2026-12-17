#' Simulate Missing Data and Measurement Schedules
#'
#' This function removes or masks the observed variables `y`
#' of simulated data
#' (an object of class `simstatespace`)
#' to mimic a measurement schedule, attrition, and missing occasions.
#' The latent variables `eta` stay complete (the truth).
#'
#' @details
#'   The mechanisms are applied in this order:
#'
#'   1. `keep`: each person keeps the listed occasions;
#'      the other rows are removed, not masked,
#'      so the `time` column shows the schedule.
#'   2. `dropout`: from the second occasion on,
#'      a person leaves at occasion \eqn{t} with probability \eqn{h_{t}}
#'      (monotone attrition); `y` is missing from then on.
#'   3. `mar`: missing at random,
#'      given the previous observed values.
#'      With `occasion = TRUE`,
#'      occasion \eqn{t} is missing with probability
#'      \eqn{
#'        \operatorname{logit}^{-1} \left(
#'          a + \mathbf{b}^{\prime} \mathbf{y}_{t - 1}^{\ast}
#'        \right)
#'      };
#'      otherwise, variable \eqn{v} is missing with probability
#'      \eqn{
#'        \operatorname{logit}^{-1} \left(
#'          a_{v} + \mathbf{b}_{v}^{\prime} \mathbf{y}_{t - 1}^{\ast}
#'        \right)
#'      },
#'      where \eqn{\mathbf{y}_{t - 1}^{\ast}} holds the last observed
#'      value of each variable.
#'      The first occasion is not masked.
#'   4. `prob`: missing completely at random.
#'
#'   Steps 3 and 4 together are not missing at random
#'   given the final data:
#'   `prob` can mask a value that `mar` used.
#'
#'   With `occasion = TRUE`, `mar` and `prob` mask whole occasions;
#'   otherwise, each variable is masked independently.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param x Object of class `simstatespace`.
#' @param keep Optional integer vector of the occasions every person keeps,
#'   or a list of `n` such vectors,
#'   for example, `attr(schedule, "index")` from [ScheduleBurst()].
#' @param dropout Optional number or numeric vector by occasion
#'   (by kept occasion, when `keep` is given).
#'   Probability of leaving at each occasion
#'   (the first element of a vector is not used).
#' @param mar Optional list with the elements `a` and `b`.
#'   With `occasion = TRUE`,
#'   `a` is a number and `b` a number or a vector of length `k`.
#'   Otherwise, `a` is a number or a vector of length `k`,
#'   and `b` is a number or a vector of length `k`
#'   (each variable on its own previous value)
#'   or a `k` by `k` matrix (row \eqn{v} for variable \eqn{v}).
#' @param prob Optional number, numeric vector by occasion,
#'   or `n` by occasion matrix.
#'   Probability of missingness completely at random.
#' @param occasion Logical.
#'   If `occasion = TRUE`, `mar` and `prob` mask whole occasions.
#'   If `occasion = FALSE`, they mask each variable independently.
#'
#' @return Returns `x` with the changed `data`
#'   and the element `missing`, a list with
#'   the call (`call`) and
#'   the proportion of missing values of `y` (`rate`).
#'
#' @examples
#' set.seed(42)
#' sim <- SimSSMVARFixed(
#'   n = 5,
#'   time = 50,
#'   mu0 = c(0, 0),
#'   sigma0_l = diag(2),
#'   alpha = c(0, 0),
#'   beta = 0.5 * diag(2),
#'   psi_l = diag(2)
#' )
#' # missing completely at random and attrition
#' miss <- SimMissing(x = sim, prob = 0.1, dropout = 0.01)
#' miss$missing$rate
#' # missing at random, on the previous values
#' miss <- SimMissing(
#'   x = sim,
#'   mar = list(a = -2, b = c(1, 0)),
#'   occasion = TRUE
#' )
#' head(as.data.frame(miss))
#'
#' @family Measurement Design Functions
#' @keywords simStateSpace design
#' @export
SimMissing <- function(x,
                       keep = NULL,
                       dropout = NULL,
                       mar = NULL,
                       prob = NULL,
                       occasion = FALSE) {
  stopifnot(
    "`x` must be an object of class `simstatespace`." =
      inherits(x = x, what = "simstatespace"),
    "`occasion` must be `TRUE` or `FALSE`." =
      isTRUE(x = occasion) || isFALSE(x = occasion)
  )
  Probability <- function(x) {
    is.numeric(x = x) && all(is.finite(x = x)) && all(x >= 0 & x <= 1)
  }
  n <- length(x = x$data)
  k <- ncol(x = x$data[[1]]$y)
  if (!is.null(x = dropout)) {
    stopifnot(
      "`dropout` must hold probabilities." = Probability(dropout)
    )
  }
  if (!is.null(x = prob)) {
    stopifnot(
      "`prob` must hold probabilities." = Probability(prob)
    )
    if (is.matrix(x = prob)) {
      stopifnot(
        "A matrix `prob` must have `n` rows." = nrow(x = prob) == n
      )
    }
  }
  if (!is.null(x = mar)) {
    .CheckMAR(mar = mar, k = k, occasion = occasion)
  }
  if (!is.null(x = keep) && !is.list(x = keep)) {
    keep <- list(keep)
  }
  if (!is.null(x = keep) && !(length(x = keep) %in% c(1, n))) {
    stop(
      "A list `keep` must have 1 or `n` elements.",
      call. = FALSE
    )
  }
  x$data <- lapply(
    X = seq_len(length.out = n),
    FUN = function(i) {
      data_i <- x$data[[i]]
      if (!is.null(x = keep)) {
        rows <- sort(x = unique(x = keep[[(i - 1) %% length(x = keep) + 1]]))
        ok <- is.numeric(x = rows) && length(x = rows) > 0 &&
          all(rows == round(x = rows)) && all(rows >= 1) &&
          all(rows <= length(x = data_i$time))
        if (!ok) {
          stop(
            "`keep` must hold occasions between 1 and `time`.",
            call. = FALSE
          )
        }
        data_i <- lapply(
          X = data_i,
          FUN = function(j) {
            # every element of the simulated data is a matrix
            j[rows, , drop = FALSE]
          }
        )
      }
      data_i$y <- .SimMissingY(
        y = data_i$y,
        dropout = dropout,
        mar = mar,
        prob = if (is.matrix(x = prob)) {
          prob[i, ]
        } else {
          prob
        },
        occasion = occasion
      )
      data_i
    }
  )
  x$missing <- list(
    call = match.call(),
    rate = mean(
      x = unlist(
        x = lapply(
          X = x$data,
          FUN = function(i) {
            is.na(x = i$y)
          }
        )
      )
    )
  )
  x
}
