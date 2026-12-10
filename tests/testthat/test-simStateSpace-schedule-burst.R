## ---- test-simStateSpace-schedule-burst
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
      desc = paste(text, "ScheduleBurst"),
      code = {
        set.seed(seed = 42)
        schedule <- ScheduleBurst(
          n = 2,
          bursts = 2,
          days = 3,
          beeps = 4,
          gap = 7,
          window = c(9, 21),
          day_length = 24,
          grid = 1
        )
        Check(schedule = schedule, n = 2, time = 2 * 3 * 4)
        index <- attr(x = schedule, which = "index")
        testthat::expect_length(object = index, n = 2)
        for (person in 1:2) {
          testthat::expect_identical(object = index[[person]][1], expected = 1L)
          testthat::expect_true(object = all(diff(x = index[[person]]) > 0))
          # the gap between the bursts: 7 days plus the night
          testthat::expect_true(
            object = max(attr(x = schedule, which = "delta_t")[[person]]) >
              7 * 24 + 12
          )
        }
        # on the grid: multiples of the grid, one in each block
        on_grid <- ScheduleBurst(n = 3, days = 2, beeps = 6, grid = 0.5)
        for (person in on_grid) {
          testthat::expect_equal(
            object = person / 0.5,
            expected = round(x = person / 0.5),
            tolerance = tol
          )
          testthat::expect_true(object = all(diff(x = person) > 0))
        }
        testthat::expect_error(
          object = ScheduleBurst(n = 1, beeps = 24, window = c(9, 10), grid = 1)
        )
        testthat::expect_error(object = ScheduleBurst(n = 1, window = c(5, 30)))
        testthat::expect_error(object = ScheduleBurst(n = 1, grid = -1))
        testthat::expect_error(object = ScheduleBurst(n = 1, bursts = 0))
        testthat::expect_error(
          object = ScheduleBurst(n = 1, bursts = 1, days = 1, beeps = 1)
        )
        testthat::expect_error(object = ScheduleBurst(n = 1, day_length = 0))
      }
    )
    testthat::test_that(
      desc = paste(text, "without a grid, times fall anywhere in a block"),
      code = {
        testthat::skip_on_cran()
        set.seed(seed = 42)
        schedule <- ScheduleBurst(
          n = 2,
          bursts = 2,
          days = 3,
          beeps = 4
        )
        Check(
          schedule = schedule,
          n = 2,
          time = 2 * 3 * 4
        )
        testthat::expect_false(
          object = all(unlist(x = schedule) == round(x = unlist(x = schedule)))
        )
      }
    )
  },
  text = "test-simStateSpace-schedule-burst",
  tol = 1e-8
)
