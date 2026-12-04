#' Exponential Measurement Schedule
#'
#' This function generates observation times
#' with independent exponential intervals
#' (a Poisson process with rate \eqn{\lambda}),
#' the usual model of irregular, unplanned measurement.
#'
#' @inherit ScheduleRandom details return
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @inheritParams ScheduleRandom
#' @param rate Positive number.
#'   Rate \eqn{\lambda} of the exponential intervals
#'   (mean interval \eqn{1 / \lambda}).
#'
#' @examples
#' set.seed(42)
#' schedule <- ScheduleExp(n = 2, time = 5, rate = 1)
#' schedule
#'
#' @family Measurement Design Functions
#' @keywords simStateSpace design
#' @export
ScheduleExp <- function(n, time, rate = 1) {
  .CheckSchedule(n = n, time = time)
  stopifnot(
    "`rate` must be a positive number." = is.numeric(x = rate) &&
      length(x = rate) == 1L && is.finite(x = rate) && rate > 0
  )
  .Schedule(
    times = lapply(
      X = seq_len(length.out = n),
      FUN = function(i) {
        cumsum(x = c(0, stats::rexp(n = time - 1, rate = rate)))
      }
    )
  )
}
