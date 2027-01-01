# lst_covarep_gci_sedreams(): SEDREAMS GCIs via covarepr (recipe a-e, Task 5)

gci_case_source <- function(id) {
  m <- jsonlite::read_json(file.path(test_path("golden", "covarep", id), "manifest.json"))
  f <- m$source$file
  src <- if (isTRUE(m$source$synth)) {
    file.path(test_path("golden", "covarep", "cases"), basename(f))
  } else {
    p <- test_path("..", "..", f)
    if (file.exists(p)) p else system.file(sub("^inst/", "", f), package = "superassp")
  }
  list(file = src, begin = m$source$begin, end = m$source$end)
}
gci_cases <- function() {
  d <- list.dirs(test_path("golden", "covarep"), recursive = FALSE, full.names = FALSE)
  d[file.exists(file.path(test_path("golden", "covarep"), d, "gci.dat"))]
}
gci_write_wav32 <- function(path, x, fs) {
  v <- as.integer(pmin(pmax(round(x * 2^31), -2^31), 2^31 - 1))
  n <- length(v)
  con <- file(path, "wb"); on.exit(close(con))
  writeBin(charToRaw("RIFF"), con); writeBin(as.integer(36L + 4L * n), con, size = 4L)
  writeBin(charToRaw("WAVEfmt "), con); writeBin(16L, con, size = 4L)
  writeBin(c(1L, 1L), con, size = 2L); writeBin(c(as.integer(fs), as.integer(fs * 4L)), con, size = 4L)
  writeBin(c(4L, 32L), con, size = 2L)
  writeBin(charToRaw("data"), con); writeBin(as.integer(4L * n), con, size = 4L)
  writeBin(v, con, size = 4L)
}
# Mute only the expected informational warnings.
gci_quiet <- function(expr) withCallingHandlers(expr, warning = function(w) {
  if (grepl("no voiced frames|no tabulated filter|parity with MATLAB|channel 1\\s+only|no polarity decision|out of time order", conditionMessage(w)))
    invokeRestart("muffleWarning")
})
gci_a1 <- function() system.file("samples", "sustained", "a1.wav", package = "superassp")

# Note: (a) re-derives the pipeline from covarepr calls; (b), the MATLAB golden, is the real guard.
test_that("wrapper == direct covarepr pipeline on the loader output (a)", {
  skip_if_not_installed("covarepr", "0.3.0")
  expect_gte(length(gci_cases()), 8L)
  for (id in gci_cases()) {
    s <- gci_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    w <- .cvp_load_wave(s$file, s$begin, s$end, fn = "t")
    pol <- gci_quiet(covarepr::cvp_polarity_reskew(w$x, w$fs))
    x <- pol * w$x
    srh <- gci_quiet(covarepr::cvp_pitch_srh(x, w$fs, 50, 500, 10))
    f0 <- stats::median(srh$F0s[srh$F0s > 50 & srh$F0s < 500 & srh$VUVDecisions == 1])
    g <- round(gci_quiet(covarepr::cvp_gci_sedreams(x, w$fs, f0, 1))$gci * w$fs)
    g <- g[is.finite(g) & g >= 1]
    v <- stats::approx(round(srh$time * w$fs), srh$VUVDecisions, xout = g, rule = 1)$y
    v[is.na(v)] <- 0
    d <- sort(unique(g[v >= 0.5]))
    got <- gci_quiet(lst_covarep_gci_sedreams(s$file, s$begin, s$end, verbose = FALSE))
    expect_identical(got$gci_times[[1]], d / w$fs, info = id)
    expect_identical(got$n_gcis, length(d), info = id)
  }
})

test_that("GCIs match MATLAB COVAREP (b)", {
  skip_if_not_installed("covarepr", "0.3.0")
  expect_gte(length(gci_cases()), 8L)
  for (id in gci_cases()) {
    s <- gci_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    w <- .cvp_load_wave(s$file, s$begin, s$end, fn = "t")
    got <- gci_quiet(lst_covarep_gci_sedreams(s$file, s$begin, s$end, verbose = FALSE))
    # the golden pipeline applies RESKEW polarity before the GCI search
    expect_gci(round(got$gci_times[[1]] * w$fs), read_golden(id, "gci"), id)
  }
})

test_that("pipeline returns 1-based ascending unique sample indices (c)", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- gci_case_source("vowel_16k")
  expect_true(file.exists(s$file))
  w <- .cvp_load_wave(s$file, fn = "t")
  p <- gci_quiet(.cvp_gci_pipeline(w$x, w$fs, fn = "t"))
  expect_named(p, c("gci", "f0mean", "polarity"))
  expect_true(all(p$gci >= 1L & p$gci <= length(w$x)))
  expect_false(is.unsorted(p$gci, strictly = TRUE))
  expect_true(p$polarity %in% c(-1, 1))
  expect_gt(p$f0mean, 50)
  # user-supplied f0mean and polarity are used verbatim
  p2 <- .cvp_gci_pipeline(w$x, w$fs, f0mean = 120, polarity = 1, fn = "t")
  expect_identical(p2$f0mean, 120)
  expect_identical(p2$polarity, 1)
  expect_error(.cvp_gci_pipeline(w$x, w$fs, polarity = 2, fn = "t"), "polarity")
  # voiced_only = FALSE keeps a superset
  p3 <- .cvp_gci_pipeline(w$x, w$fs, f0mean = 120, polarity = 1, voiced_only = FALSE, fn = "t")
  expect_true(all(p2$gci %in% p3$gci))
})

test_that("windowing: times are relative to the window (d)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- gci_a1(); skip_if(f == "", "Test file not found")
  r <- gci_quiet(lst_covarep_gci_sedreams(f, beginTime = 1.5, endTime = 1.75, verbose = FALSE))
  expect_gt(r$n_gcis, 0L)
  expect_true(all(r$gci_times[[1]] > 0 & r$gci_times[[1]] <= 0.25))
  expect_equal(r$n_gcis, length(r$gci_times[[1]]))
  expect_identical(r$file, f)
})

test_that("out-of-order covarepr output is sorted with a warning", {
  skip_if_not_installed("covarepr", "0.3.0")
  x <- sin(2 * pi * 120 * (0:15999) / 16000)
  local_mocked_bindings(
    cvp_gci_sedreams = function(...) list(gci = c(0.5, 0.1, 0.3, -1 / 16000, 0.1)),
    cvp_pitch_srh = function(...) list(F0s = rep(120, 10), VUVDecisions = rep(1, 10),
                                       SRHVal = rep(1, 10), time = seq(0.05, 0.95, length.out = 10)),
    cvp_polarity_reskew = function(...) 1,
    .package = "covarepr"
  )
  expect_warning(p <- .cvp_gci_pipeline(x, 16000, fn = "t"), "out of time order")
  expect_identical(p$gci, as.integer(round(c(0.1, 0.3, 0.5) * 16000)))
})

test_that("real input with out-of-order covarepr GCIs is sorted with a warning", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- gci_a1(); skip_if(f == "", "Test file not found")
  expect_warning(r <- lst_covarep_gci_sedreams(f, verbose = FALSE), "out of time order")
  expect_false(is.unsorted(r$gci_times[[1]], strictly = TRUE))
})

test_that("unvoiced / silent input: n_gcis == 0 with warning; batch continues (e)", {
  skip_if_not_installed("covarepr", "0.3.0")
  good <- gci_a1(); skip_if(good == "", "Test file not found")
  silent <- tempfile(fileext = ".wav"); on.exit(unlink(silent), add = TRUE)
  gci_write_wav32(silent, rep(0, 16000), 16000)
  expect_warning(r <- lst_covarep_gci_sedreams(c(silent, good), verbose = FALSE), "no voiced frames")
  expect_identical(r$n_gcis[1], 0L)
  expect_length(r$gci_times[[1]], 0L)
  expect_gt(r$n_gcis[2], 0L)
  # MATLAB failed on white noise (no voiced frame); so must we, gracefully
  nz <- file.path(test_path("golden", "covarep", "cases"), "noise_16k.wav")
  expect_true(file.exists(nz))
  expect_warning(rn <- lst_covarep_gci_sedreams(nz, verbose = FALSE), "no voiced frames")
  expect_identical(rn$n_gcis, 0L)
  # missing file and empty window do not abort the batch
  expect_warning(r2 <- lst_covarep_gci_sedreams(c("/no/such.wav", good), verbose = FALSE), "skipped")
  expect_identical(r2$n_gcis[1], 0L)
  expect_gt(r2$n_gcis[2], 0L)
  expect_warning(r3 <- lst_covarep_gci_sedreams(c(good, good), beginTime = c(0, 100),
                                                endTime = c(0, 101), verbose = FALSE), "skipped")
  expect_gt(r3$n_gcis[1], 0L)
  expect_identical(r3$n_gcis[2], 0L)
})

test_that("return_jstf gives a JsonTrackObj", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- gci_a1(); skip_if(f == "", "Test file not found")
  r <- gci_quiet(lst_covarep_gci_sedreams(f, return_jstf = TRUE, verbose = FALSE))
  expect_s3_class(r, "JsonTrackObj")
})

test_that("bad arguments abort up front, not per file", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- gci_a1(); skip_if(f == "", "Test file not found")
  expect_error(lst_covarep_gci_sedreams(f, polarity = 2, verbose = FALSE), "polarity")
  expect_error(lst_covarep_gci_sedreams(f, f0mean = -5, verbose = FALSE), "f0mean")
  expect_error(lst_covarep_gci_sedreams(f, f0mean = NA_real_, verbose = FALSE), "f0mean")
  expect_error(lst_covarep_gci_sedreams(f, voiced_only = NA, verbose = FALSE), "voiced_only")
})
