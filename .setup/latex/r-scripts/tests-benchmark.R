# find root directory
rproj <- rprojroot::is_rstudio_project
# load functions
source(
  file = rproj$find_file(
    ".setup",
    "load",
    "load.R"
  )
)
Load(rproj)
# load data
x <- list.files(
  path = rproj$find_file(
    "data"
  ),
  pattern = "\\.rda$",
  full.names = TRUE,
  all.files = TRUE,
  recursive = TRUE
)
x <- c(
  x,
  list.files(
    path = rproj$find_file(
      ".setup",
      "data-dependencies"
    ),
    pattern = "\\.rda$",
    full.names = TRUE,
    all.files = TRUE,
    recursive = TRUE
  )
)
if (length(x = x) > 0) {
  for (i in seq_along(along.with = x)) {
    load(file = x[i])
  }
  rm(i)
}
rm(x)
# run tests_benchmark
invisible(
  x = lapply(
    X = rproj$find_file(
      ".setup",
      "tests-benchmark"
    ),
    FUN = function(x) {
      x <- list.files(
        path = x,
        pattern = "\\.R$",
        full.names = TRUE,
        all.files = TRUE,
        recursive = TRUE
      )
      if (length(x = x) > 0) {
        lapply(
          X = x,
          FUN = function(file) {
            # a file-level skip (testthat::skip_on_cran() outside
            # test_that()) skips that file, not the build
            tryCatch(
              expr = source(file = file),
              skip = function(cond) {
                message(
                  paste0(
                    "Skipped ",
                    basename(path = file),
                    ": ",
                    conditionMessage(c = cond)
                  )
                )
              }
            )
          }
        )
      }
    }
  )
)
rm(rproj)
