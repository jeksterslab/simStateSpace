#' Jittered Measurement Schedule
#'
#' This function generates observation times
#' on a jittered grid:
#' occasion \eqn{t = 0, \dots, T - 1} of each person is measured at
#' \eqn{\Delta t \left( t + u_{t} \right)},
#' with \eqn{u_{t} \sim U \left( - j, j \right)},
#' as in stratified random sampling of ecological momentary assessments.
#' With `jitter = 0`, the schedule is the regular grid.
#'
#' @details
#'   The times of each person are shifted to start at 0.
#'   The attribute `delta_t` holds the intervals
#'   for the `delta_t` argument of the continuous-time simulators,
#'   for example, [SimSSMOUFixed()] and [SimSSMLinSDEIVary()].
#'   For the same schedule for every person, use `n = 1`
#'   and pass `attr(x, "delta_t")[[1]]`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param n Positive integer.
#'   Number of individuals.
#' @param time Positive integer.
#'   Number of measurement occasions (at least 2).
#' @param delta_t Positive number.
#'   Spacing of the grid.
#' @param jitter Number in \eqn{\left[ 0, 0.5 \right)}.
#'   Half-width of the uniform jitter, as a proportion of `delta_t`.
#'   Values below 0.5 keep the occasions in order.
#'
#' @return Returns a list of length `n`.
#'   Each element is a numeric vector of `time` observation times.
#'   The attribute `delta_t` is a list of length `n`;
#'   each element is a numeric vector of the `time - 1` intervals.
#'
#' @examples
#' set.seed(42)
#' schedule <- ScheduleRandom(n = 2, time = 5, delta_t = 1, jitter = 0.4)
#' schedule
#'
#' @family Measurement Design Functions
#' @keywords simStateSpace design
#' @export
ScheduleRandom <- function(n, time, delta_t = 1, jitter = 0) {
  .CheckSchedule(n = n, time = time)
  stopifnot(
    "`delta_t` must be a positive number." = is.numeric(x = delta_t) &&
      length(x = delta_t) == 1L && is.finite(x = delta_t) && delta_t > 0,
    "`jitter` must be a number in [0, 0.5)." = is.numeric(x = jitter) &&
      length(x = jitter) == 1L && is.finite(x = jitter) &&
      jitter >= 0 && jitter < 0.5
  )
  grid <- seq_len(length.out = time) - 1
  .Schedule(
    times = lapply(
      X = seq_len(length.out = n),
      FUN = function(i) {
        delta_t * (
          grid + stats::runif(n = time, min = -jitter, max = jitter)
        )
      }
    )
  )
}
