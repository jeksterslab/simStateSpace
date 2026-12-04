.Wide <- function(x,
                  eta,
                  burnin = 0,
                  reset_time = TRUE) {
  if (is.list(x = x$args$delta_t)) {
    stop(
      "The wide format needs occasions shared by every person; ",
      "with person-specific intervals, use `long = TRUE`.",
      call. = FALSE
    )
  }
  long <- .Long(
    x = x,
    eta = eta,
    burnin = burnin,
    reset_time = reset_time
  )
  dims <- attributes(x = long)
  # balanced when every person has the same occasions, without repeats, and
  # one id; this per-person check avoids unique() over every row
  time_1 <- x$data[[1]]$time
  ids <- vapply(
    X = x$data,
    FUN = function(i) {
      i$id[1]
    },
    FUN.VALUE = numeric(length = 1)
  )
  fast <- burnin == 0 && !anyDuplicated(x = time_1) &&
    !anyDuplicated(x = ids) &&
    all(
      vapply(
        X = x$data,
        FUN = function(i) {
          identical(x = i$time, y = time_1) && all(i$id == i$id[1])
        },
        FUN.VALUE = logical(length = 1)
      )
    )
  varying <- colnames(x = long)[-c(1, 2)]
  if (fast) {
    times <- as.vector(x = time_1)
    m <- length(x = times)
    rows <- length(x = ids)
    balanced <- TRUE
  } else {
    times <- unique(x = long[, "time"])
    m <- length(x = times)
    rows <- nrow(x = long) / m
    ids <- unique(x = long[, "id"])
    # every person has the same occasions in the same order, so each
    # person's block can be laid out as one row (same columns as
    # stats::reshape())
    balanced <- rows == dims$n && rows == floor(x = rows) &&
      all(long[, "time"] == rep(x = times, times = rows)) &&
      all(long[, "id"] == rep(x = ids, each = m))
  }
  if (balanced) {
    values <- long[, varying, drop = FALSE]
    dim(x = values) <- c(m, rows, length(x = varying))
    values <- aperm(
      a = values,
      perm = c(3, 1, 2)
    )
    dim(x = values) <- c(m * length(x = varying), rows)
    out <- cbind(
      ids,
      t(x = values)
    )
    dimnames(x = out) <- list(
      NULL,
      c(
        "id",
        paste(
          rep(x = varying, times = m),
          rep(x = times, each = length(x = varying)),
          sep = "_"
        )
      )
    )
  } else {
    out <- as.matrix(
      x = stats::reshape(
        data = as.data.frame(
          x = long
        ),
        timevar = "time",
        idvar = "id",
        direction = "wide",
        sep = "_"
      )
    )
    rownames(x = out) <- NULL
  }
  attributes(x = out)$n <- dims$n
  attributes(x = out)$m <- dims$m
  attributes(x = out)$k <- dims$k
  attributes(x = out)$p <- dims$p
  attributes(x = out)$j <- dims$j
  out
}
