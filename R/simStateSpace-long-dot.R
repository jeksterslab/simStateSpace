.Long <- function(x,
                  eta,
                  burnin = 0,
                  reset_time = TRUE) {
  stopifnot(
    burnin >= 0
  )
  first <- x$data[[1]]
  obs <- first$y
  k <- dim(x = obs)[2]
  y_names <- paste0("y", seq_len(length.out = k))
  varnames <- c(
    "id",
    "time",
    y_names
  )
  lats <- first$eta
  p <- dim(x = lats)[2]
  eta_names <- paste0("eta", seq_len(length.out = p))
  varnames <- c(
    varnames,
    eta_names
  )
  if (x$model$covariates) {
    covs <- first$x
    j <- dim(x = covs)[2]
    x_names <- paste0("x", seq_len(length.out = j))
    varnames <- c(
      varnames,
      x_names
    )
  } else {
    j <- 0
  }
  if (!eta) {
    varnames <- varnames[!(varnames %in% eta_names)]
  }
  # fill a preallocated matrix; binding per-person blocks copies the data
  # once per person
  rows <- vapply(
    X = x$data,
    FUN = function(i) {
      length(x = i$time)
    },
    FUN.VALUE = numeric(length = 1)
  )
  last <- cumsum(x = rows)
  out <- matrix(
    data = 0.0,
    nrow = last[length(x = last)],
    ncol = length(x = varnames),
    dimnames = list(
      NULL,
      varnames
    )
  )
  cols_y <- 2 + seq_len(length.out = k)
  cols_eta <- 2 + k + seq_len(length.out = p)
  cols_x <- 2 + k + eta * p + seq_len(length.out = j)
  for (i in seq_along(along.with = x$data)) {
    data_i <- x$data[[i]]
    index <- (last[i] - rows[i] + 1):last[i]
    out[index, 1] <- data_i$id
    out[index, 2] <- data_i$time
    out[index, cols_y] <- data_i$y
    if (eta) {
      out[index, cols_eta] <- data_i$eta
    }
    if (j > 0) {
      out[index, cols_x] <- data_i$x
    }
  }
  # ids and occasions from each person's vectors: unique() over every row
  # costs as much as filling the matrix
  ids <- vapply(
    X = x$data,
    FUN = function(i) {
      i$id[1]
    },
    FUN.VALUE = numeric(length = 1)
  )
  time_1 <- x$data[[1]]$time
  same <- all(
    vapply(
      X = x$data,
      FUN = function(i) {
        identical(x = i$time, y = time_1)
      },
      FUN.VALUE = logical(length = 1)
    )
  )
  if (same) {
    time <- unique(x = time_1)
  } else {
    time <- unique(
      x = unlist(
        x = lapply(
          X = x$data,
          FUN = function(i) {
            i$time
          }
        )
      )
    )
  }
  if (burnin > 0 && same) {
    time <- sort(x = time)
    m <- length(x = time)
    if (burnin >= m) {
      stop(
        "`burnin` should not be greater than the measurement occasions.\n"
      )
    }
    time <- time[-seq_len(length.out = burnin)]
    out <- out[
      which(
        x = out[, "time"] %in% time
      ), ,
      drop = FALSE
    ]
    if (reset_time) {
      out[, "time"] <- out[, "time"] - time[1]
      time <- time - time[1]
    }
  }
  if (burnin > 0 && !same) {
    # occasions differ across persons (irregular intervals or schedules):
    # drop the first `burnin` occasions of each person
    kept <- rows > burnin
    if (!any(kept)) {
      stop(
        "`burnin` should not be greater than the measurement occasions.\n"
      )
    }
    index <- unlist(
      x = lapply(
        X = which(x = kept),
        FUN = function(i) {
          (last[i] - rows[i] + burnin + 1):last[i]
        }
      )
    )
    out <- out[index, , drop = FALSE]
    ids <- ids[kept]
    if (reset_time) {
      # each person's own first remaining time
      first <- match(x = out[, "id"], table = out[, "id"])
      out[, "time"] <- out[, "time"] - out[first, "time"]
    }
    time <- unique(x = out[, "time"])
  }
  attributes(x = out)$n <- length(
    x = unique(x = ids)
  )
  attributes(x = out)$m <- length(
    x = unique(x = time)
  )
  attributes(x = out)$k <- k
  attributes(x = out)$p <- p
  attributes(x = out)$j <- j
  out
}
