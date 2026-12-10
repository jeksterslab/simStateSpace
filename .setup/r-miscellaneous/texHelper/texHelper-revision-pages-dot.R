#' Pages of the Revisions in a Manuscript
#'
#' Reads the pages that the manuscript writes at each `\revlabel{<key>}`
#' (`<manuscript>-revpages.csv` in the `pdf` folder),
#' for the page numbers in a response letter.
#' The first line of the file gives the view of that build
#' (`view,clean` or `view,tracked`).
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @returns Returns a list:
#'   `view` (`"clean"`, `"tracked"`, or `NA` without the file),
#'   `pages` (named character vector: the page of each key),
#'   and `stale` (`TRUE` when the file is older than the manuscript).
#'
#' @param manuscript Character string.
#'   Name of the manuscript `.Rtex` file, without the extension.
#' @param path Character string.
#'   Path to the folder of the manuscript (`.setup/latex`).
#'
#' @examples
#' \dontrun{
#' .RevisionPages(
#'   manuscript = "manExample-manuscript",
#'   path = file.path(".setup", "latex")
#' )
#' }
#'
#' @family Revision Functions
#' @keywords texHelper revision internal
#' @noRd
.RevisionPages <- function(manuscript,
                           path) {
  rtex <- file.path(path, paste0(manuscript, ".Rtex"))
  csv <- file.path(path, "pdf", paste0(manuscript, "-revpages.csv"))
  if (file.exists(csv)) {
    lines <- readLines(con = csv, warn = FALSE)
    lines <- lines[grepl(pattern = ",", x = lines, fixed = TRUE)]
    key <- trimws(x = sub(pattern = ",.*$", replacement = "", x = lines))
    value <- trimws(
      x = sub(pattern = "^[^,]*,", replacement = "", x = lines)
    )
    keep <- key != "view" & !duplicated(x = key)
    list(
      view = value[key == "view"][1],
      pages = stats::setNames(object = value[keep], nm = key[keep]),
      stale = file.exists(rtex) &&
        file.mtime(csv) < file.mtime(rtex)
    )
  } else {
    list(
      view = NA_character_,
      pages = character(length = 0),
      stale = FALSE
    )
  }
}
