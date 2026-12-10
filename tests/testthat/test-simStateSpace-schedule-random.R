## ---- test-simStateSpace-schedule-random
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    Check <- function(schedule, n, time) {
      testthat::expect_length(object = schedule, n = n)
      delta_t <- attr(x = schedule, which = "delta_t")
      for (person in seq_len(length.out = n)) {
        testthat::expect_length(object = schedule[[person]], n = time)
        testthat::expect_identical(object = schedule[[person]][1], expected = 0)
        testthat::expect_true(object = all(delta_t[[person]] > 0))
        testthat::expect_equal(
          object = delta_t[[person]],
          expected = diff(x = schedule[[person]]),
          tolerance = tol
        )
      }
    }
    testthat::test_that(
      desc = paste(text, "ScheduleRandom"),
      code = {
        set.seed(seed = 42)
        schedule <- ScheduleRandom(n = 3, time = 10, delta_t = 2, jitter = 0.4)
        Check(schedule = schedule, n = 3, time = 10)
        for (person in 1:3) {
          testthat::expect_true(
            object = all(
              attr(x = schedule, which = "delta_t")[[person]] > 2 * 0.2 - tol
            )
          )
        }
        regular <- ScheduleRandom(n = 2, time = 4, delta_t = 0.5)
        testthat::expect_equal(
          object = regular[[2]],
          expected = c(0, 0.5, 1, 1.5),
          tolerance = tol
        )
        testthat::expect_error(
          object = ScheduleRandom(n = 1, time = 4, jitter = 0.5)
        )
        testthat::expect_error(object = ScheduleRandom(n = 1, time = 1))
      }
    )
  },
  text = "test-simStateSpace-schedule-random",
  tol = 1e-8
)
