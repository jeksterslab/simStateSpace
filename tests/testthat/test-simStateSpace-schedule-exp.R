## ---- test-simStateSpace-schedule-exp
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
      desc = paste(text, "ScheduleExp"),
      code = {
        set.seed(seed = 42)
        schedule <- ScheduleExp(n = 4, time = 6, rate = 2)
        Check(schedule = schedule, n = 4, time = 6)
        set.seed(seed = 42)
        many <- ScheduleExp(n = 1, time = 20001, rate = 2)
        testthat::expect_equal(
          object = mean(x = attr(x = many, which = "delta_t")[[1]]),
          expected = 0.5,
          tolerance = 0.05
        )
        testthat::expect_error(object = ScheduleExp(n = 1, time = 3, rate = 0))
      }
    )
  },
  text = "test-simStateSpace-schedule-exp",
  tol = 1e-8
)
