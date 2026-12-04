.BlockDiag <- function(blocks) {
  # Block diagonal matrix from a list of square matrices.
  sizes <- vapply(
    X = blocks,
    FUN = nrow,
    FUN.VALUE = integer(length = 1)
  )
  p <- sum(sizes)
  out <- matrix(data = 0, nrow = p, ncol = p)
  end <- cumsum(x = sizes)
  start <- end - sizes + 1
  for (i in seq_along(along.with = blocks)) {
    if (sizes[i] > 0) {
      idx <- start[i]:end[i]
      out[idx, idx] <- blocks[[i]]
    }
  }
  out
}
