.SimMissingY <- function(y, dropout, mar, prob, occasion) {
  # Mask the `l` by `k` matrix `y` of one person:
  # dropout, then MAR on the last observed values, then MCAR.
  l <- nrow(x = y)
  k <- ncol(x = y)
  if (length(x = dropout) > 1 && length(x = dropout) != l) {
    stop(
      "A vector `dropout` must have one probability per occasion.",
      call. = FALSE
    )
  }
  if (!is.null(x = dropout) && l > 1) {
    h <- rep_len(x = dropout, length.out = l)[-1]
    left <- which(x = stats::runif(n = l - 1) < h)
    if (length(x = left) > 0) {
      y[(left[1] + 1):l, ] <- NA
    }
  }
  if (!is.null(x = mar) && l > 1) {
    last <- y[1, ]
    for (t in 2:l) {
      if (occasion) {
        p <- stats::plogis(
          q = mar$a + sum(rep_len(x = mar$b, length.out = k) * last)
        )
        miss <- rep(x = stats::runif(n = 1) < p, times = k)
      } else {
        lin <- if (is.matrix(x = mar$b)) {
          as.vector(x = mar$b %*% last)
        } else {
          rep_len(x = mar$b, length.out = k) * last
        }
        p <- stats::plogis(q = rep_len(x = mar$a, length.out = k) + lin)
        miss <- stats::runif(n = k) < p
      }
      y[t, miss] <- NA
      seen <- !is.na(x = y[t, ])
      last[seen] <- y[t, seen]
    }
  }
  if (!is.null(x = prob)) {
    if (length(x = prob) > 1 && length(x = prob) != l) {
      stop(
        "A vector `prob` must have one probability per occasion.",
        call. = FALSE
      )
    }
    p <- rep_len(x = prob, length.out = l)
    if (occasion) {
      y[stats::runif(n = l) < p, ] <- NA
    } else {
      y[matrix(data = stats::runif(n = l * k), nrow = l) < p] <- NA
    }
  }
  y
}
