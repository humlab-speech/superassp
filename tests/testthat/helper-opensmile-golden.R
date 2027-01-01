# Reference values from the SMILExtract CLI (golden/emobase/).
golden_file <- function(f) testthat::test_path("golden", "emobase", f)

# The tiled 10 s recording behind the *_long cases.
golden_long_wav <- function() {
  x <- read_audio(golden_file("mono16k_2s.wav"))
  x$audio <- matrix(rep(x$audio[, 1], 5), ncol = 1)
  attr(x, "fileInfo") <- c(21L, 2L)
  out <- tempfile(fileext = ".wav")
  write_ssff(x, out)
  out
}

# Off the reference platform: relative bound plus a small absolute floor, since
# several features are essentially zero.
golden_close <- function(x, g) all(abs(unname(x) - g) <= 1e-4 * abs(g) + 1e-8)

expect_golden <- function(result, case) {
  ref <- utils::read.csv(golden_file(paste0(case, ".csv")), colClasses = "character")
  x <- unlist(result)
  g <- as.numeric(ref$value)
  testthat::expect_identical(names(x), ref$name, info = case)
  if (length(x) != length(g)) return(invisible())
  if (Sys.info()[["sysname"]] == "Darwin" && Sys.info()[["machine"]] == "arm64") {
    # where the reference was made: equal in every digit the CLI printed
    testthat::expect_identical(sprintf("%e", unname(x)), sprintf("%e", g), info = case)
  } else {
    # say which features differ, and by how much: CI logs are all there is
    off <- which(!(abs(unname(x) - g) <= 1e-4 * abs(g) + 1e-8))
    worst <- off[order(-abs(unname(x) - g)[off] / (abs(g[off]) + 1e-8))]
    testthat::expect(golden_close(x, g), sprintf(
      "%s: %d of %d values outside the bound. Worst: %s", case, length(off), length(g),
      paste(sprintf("%s got %.7g ref %.7g", ref$name[worst], unname(x)[worst], g[worst])[seq_len(min(15, length(worst)))],
            collapse = "; ")))
  }
}
