#' Numbers as Code
#'
#' Six significant digits for starting values (a label is given),
#' fifteen for fixed values.
#'
#' @param values Numeric vector.
#' @param labels Character vector. `NA` for fixed values.
#'
#' @return Returns a character vector.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' .CodeNum(values = c(1 / 3, 1), labels = c("beta_1_1", NA))
#'
#' @noRd
.CodeNum <- function(values,
                     labels = NA_character_) {
  digits <- ifelse(
    test = is.na(x = rep_len(x = labels, length.out = length(x = values))),
    yes = 15,
    no = 6
  )
  vapply(
    X = seq_along(along.with = values),
    FUN = function(i) {
      formatC(x = values[i], digits = digits[i], format = "g", width = 1)
    },
    FUN.VALUE = character(length = 1)
  )
}
