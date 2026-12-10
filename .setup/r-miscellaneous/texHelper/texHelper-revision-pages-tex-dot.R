#' Pages of the Revisions as LaTeX
#'
#' Writes the LaTeX definitions for the page numbers in a response letter:
#' `\revview` (`clean` or `tracked-changes`), one `revpage@<key>` macro per
#' page (printed by `\pg{<key>}` and `\pp{<key>}`), and `\revpagenote`,
#' a note when the pages are missing or stale,
#' or when a key that the letter cites has no page.
#' The note needs the LaTeX package `todonotes`.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @returns Returns a character vector of LaTeX lines.
#'
#' @param pages List.
#'   Output of `.RevisionPages()`.
#' @param letter Character string.
#'   Path to the letter `.Rtex` file (to find the keys it cites).
#'
#' @examples
#' \dontrun{
#' .RevisionPagesTex(
#'   pages = .RevisionPages(
#'     manuscript = "manExample-manuscript",
#'     path = file.path(".setup", "latex")
#'   ),
#'   letter = knitr::current_input(dir = TRUE)
#' )
#' }
#'
#' @family Revision Functions
#' @keywords texHelper revision internal
#' @noRd
.RevisionPagesTex <- function(pages,
                              letter) {
  # a key in a LaTeX comment is not cited
  text <- sub(
    pattern = "(^|[^\\\\])%.*$",
    replacement = "\\1",
    x = readLines(con = letter, warn = FALSE)
  )
  cited <- unlist(
    x = regmatches(
      x = text,
      m = gregexpr(
        pattern = "\\\\p[pg]\\{[A-Za-z0-9:._-]+\\}",
        text = text
      )
    )
  )
  cited <- unique(
    x = gsub(pattern = "^\\\\p[pg]\\{|\\}$", replacement = "", x = cited)
  )
  absent <- setdiff(x = cited, y = names(x = pages$pages))
  note <- character(length = 0)
  if (is.na(x = pages$view)) {
    view <- "??"
    note <- paste(
      "Page numbers are not available: compile the manuscript",
      "(\\texttt{make latex}), then this letter again."
    )
  } else {
    view <- pages$view
    if (view == "tracked") {
      view <- "tracked-changes"
    }
    if (pages$stale) {
      note <- paste(
        "Page numbers come from an earlier build of the manuscript:",
        "run \\texttt{make latex} again."
      )
    }
    if (length(x = absent) > 0) {
      note <- c(
        note,
        paste0(
          "No page in the manuscript for: ",
          paste(
            "\\texttt{\\detokenize{",
            absent,
            "}}",
            sep = "",
            collapse = ", "
          ),
          "."
        )
      )
    }
  }
  macros <- character(length = 0)
  if (length(x = pages$pages) > 0) {
    macros <- paste0(
      "\\@namedef{revpage@",
      names(x = pages$pages),
      "}{",
      pages$pages,
      "}"
    )
  }
  if (length(x = note) > 0) {
    note <- paste0("\\todo[inline]{", paste(note, collapse = " "), "}")
  } else {
    note <- ""
  }
  c(
    "\\makeatletter",
    paste0("\\def\\revview{", view, "}"),
    macros,
    "\\makeatother",
    paste0("\\newcommand{\\revpagenote}{", note, "}")
  )
}
