.Schedule <- function(times) {
  # Observation times of each person, shifted to start at 0,
  # with the intervals as the attribute `delta_t`
  # (ready for the `delta_t` argument of the continuous-time simulators).
  times <- lapply(
    X = times,
    FUN = function(i) {
      i - i[1]
    }
  )
  attr(x = times, which = "delta_t") <- lapply(
    X = times,
    FUN = diff
  )
  times
}
