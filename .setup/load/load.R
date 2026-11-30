#' Attach the Depends and Load R Scripts in `R`, `.setup/r-dependencies`,
#' `.setup/r-miscellaneous`
#'
#' @param rproj Object.
#'   Output of `rprojroot::is_rstudio_project`
Load <- function(rproj) {
  # attaches the packages in the project's Depends, as library() does,
  # then sources the R scripts in the project's R, .setup/r-dependencies,
  # and .setup/r-miscellaneous folders
  description <- rproj$find_file(
    "DESCRIPTION"
  )
  if (file.exists(description)) {
    depends <- read.dcf(
      file = description,
      fields = "Depends"
    )[1, 1]
    if (!is.na(x = depends)) {
      depends <- trimws(
        x = sub(
          pattern = "\\(.*$",
          replacement = "",
          x = strsplit(
            x = depends,
            split = ","
          )[[1]]
        )
      )
      depends <- setdiff(
        x = depends[nzchar(x = depends)],
        y = "R"
      )
      for (i in depends) {
        if (requireNamespace(package = i, quietly = TRUE)) {
          suppressPackageStartupMessages(
            expr = library(
              package = i,
              character.only = TRUE
            )
          )
        }
      }
    }
  }
  x <- list.files(
    path = rproj$find_file(
      "R"
    ),
    pattern = "\\.R$",
    full.names = TRUE,
    all.files = TRUE,
    recursive = TRUE
  )
  x <- c(
    x,
    list.files(
      path = rproj$find_file(
        ".setup",
        "r-dependencies"
      ),
      pattern = "\\.R$",
      full.names = TRUE,
      all.files = TRUE,
      recursive = TRUE
    )
  )
  x <- c(
    x,
    list.files(
      path = rproj$find_file(
        ".setup",
        "r-miscellaneous"
      ),
      pattern = "\\.R$",
      full.names = TRUE,
      all.files = TRUE,
      recursive = TRUE
    )
  )
  if (length(x = x) > 0) {
    invisible(
      x = lapply(
        X = x,
        FUN = source
      )
    )
  }
}
