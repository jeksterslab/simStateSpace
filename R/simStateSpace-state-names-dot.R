.StateNames <- function(prefix,
                        k) {
  # `<prefix>_1`, ..., `<prefix>_k` for each prefix, in blocks.
  as.vector(
    x = vapply(
      X = prefix,
      FUN = function(i) {
        paste0(i, "_", seq_len(length.out = k))
      },
      FUN.VALUE = character(length = k)
    )
  )
}
