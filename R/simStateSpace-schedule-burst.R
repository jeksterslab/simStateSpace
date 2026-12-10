#' Measurement-Burst Schedule
#'
#' This function generates observation times
#' of a measurement-burst design:
#' `bursts` bursts of `days` days,
#' separated by `gap` days without measurement,
#' with `beeps` occasions a day within the waking `window`.
#' The window is split into `beeps` equal blocks,
#' and each occasion is drawn uniformly within its block
#' (stratified random sampling, as in most
#' ecological momentary assessment protocols).
#'
#' @details
#'   Times are in the units of `day_length`
#'   (hours with the default `day_length = 24`).
#'   The times of each person are shifted to start at 0,
#'   and each person has `bursts * days * beeps` occasions.
#'   The attribute `delta_t` holds the intervals
#'   for the `delta_t` argument of the continuous-time simulators,
#'   for example, [SimSSMOUFixed()] and [SimSSMLinSDEIVary()].
#'
#'   For discrete-time models, give `grid`:
#'   each occasion is drawn from the grid points
#'   (multiples of `grid`) within its block,
#'   and the attribute `index` holds,
#'   for each person, the grid occasions measured.
#'   Simulate the model on the grid
#'   (`time = max(unlist(attr(x, "index")))`)
#'   and keep the measured occasions with
#'   `SimMissing(x, keep = attr(schedule, "index"))`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inheritParams ScheduleRandom
#' @param bursts Positive integer.
#'   Number of bursts.
#' @param days Positive integer.
#'   Number of days in each burst.
#' @param beeps Positive integer.
#'   Number of occasions a day.
#' @param gap Non-negative integer.
#'   Number of days between the end of one burst
#'   and the start of the next.
#' @param window Numeric vector of length 2.
#'   Start and end of the daily measurement window,
#'   in the units of `day_length`.
#' @param day_length Positive number.
#'   Length of a day in the time unit.
#' @param grid Optional positive number.
#'   Spacing of the grid of a discrete-time model.
#'
#' @return Returns a list of length `n`.
#'   Each element is a numeric vector of the observation times.
#'   The attribute `delta_t` is a list of length `n`;
#'   each element is a numeric vector of the intervals.
#'   With `grid`, the attribute `index` is a list of length `n`;
#'   each element is an integer vector of the grid occasions measured
#'   (1 is time 0).
#'
#' @examples
#' set.seed(42)
#' # two bursts of three days, four beeps a day from 9 to 21 hours
#' schedule <- ScheduleBurst(
#'   n = 2,
#'   bursts = 2,
#'   days = 3,
#'   beeps = 4,
#'   gap = 7,
#'   window = c(9, 21),
#'   day_length = 24,
#'   grid = 1
#' )
#' schedule[[1]]
#' attr(schedule, "index")[[1]]
#'
#' @family Measurement Design Functions
#' @keywords simStateSpace design
#' @export
ScheduleBurst <- function(n,
                          bursts = 3,
                          days = 7,
                          beeps = 5,
                          gap = 28,
                          window = c(9, 21),
                          day_length = 24,
                          grid = NULL) {
  .CheckSchedule(n = n)
  Count <- function(x, min) {
    is.numeric(x = x) && length(x = x) == 1L && is.finite(x = x) &&
      x >= min && x == round(x = x)
  }
  Positive <- function(x) {
    is.numeric(x = x) && length(x = x) == 1L && is.finite(x = x) && x > 0
  }
  Window <- function(x, max) {
    is.numeric(x = x) && length(x = x) == 2L && all(is.finite(x = x)) &&
      x[1] >= 0 && x[2] > x[1] && x[2] <= max
  }
  stopifnot(
    "`bursts` must be a positive integer." = Count(bursts, 1),
    "`days` must be a positive integer." = Count(days, 1),
    "`beeps` must be a positive integer." = Count(beeps, 1),
    "`gap` must be a non-negative integer." = Count(gap, 0),
    "`day_length` must be a positive number." = Positive(x = day_length),
    "`window` must be increasing and within the day." =
      Window(x = window, max = day_length),
    "`bursts * days * beeps` must be at least 2." = bursts * days * beeps > 1
  )
  if (!is.null(x = grid)) {
    stopifnot(
      "`grid` must be a positive number." = is.numeric(x = grid) &&
        length(x = grid) == 1L && is.finite(x = grid) && grid > 0
    )
  }
  day <- rep(
    x = rep(x = seq_len(length.out = days) - 1, each = beeps),
    times = bursts
  ) + rep(
    x = (seq_len(length.out = bursts) - 1) * (days + gap),
    each = days * beeps
  )
  block <- rep(
    x = seq_len(length.out = beeps) - 1,
    times = bursts * days
  )
  width <- (window[2] - window[1]) / beeps
  start <- day * day_length + window[1] + width * block
  if (!is.null(x = grid)) {
    # grid points in each block [start, start + width)
    eps <- sqrt(x = .Machine$double.eps)
    low <- ceiling(x = start / grid - eps)
    high <- ceiling(x = (start + width) / grid - eps) - 1
    if (any(high < low)) {
      stop(
        "A block of the window holds no grid point; use a smaller `grid`.",
        call. = FALSE
      )
    }
  }
  out <- .Schedule(
    times = lapply(
      X = seq_len(length.out = n),
      FUN = function(i) {
        u <- stats::runif(n = length(x = block))
        if (is.null(x = grid)) {
          start + width * u
        } else {
          grid * (low + floor(x = u * (high - low + 1)))
        }
      }
    )
  )
  if (!is.null(x = grid)) {
    attr(x = out, which = "index") <- lapply(
      X = out,
      FUN = function(i) {
        as.integer(x = round(x = i / grid)) + 1L
      }
    )
  }
  out
}
