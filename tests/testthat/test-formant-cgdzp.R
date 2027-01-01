# trk_formant_cgdzp on covarepr (recipe a-g). Goldens: MATLAB COVAREP formant_CGDZP(x, fs, 30, 10).

cg_cases <- function() {
  d <- list.dirs(test_path("golden", "covarep"), recursive = FALSE, full.names = FALSE)
  d[file.exists(file.path(test_path("golden", "covarep"), d, "cgdzp_formants.dat"))]
}
# Only the expected informational warnings are muted.
cg_quiet <- function(expr) withCallingHandlers(expr, warning = function(w) {
  if (grepl("no tabulated filter|parity with MATLAB|channel 1\\s+only", conditionMessage(w))) {
    invokeRestart("muffleWarning")
  }
})
cg_wav <- function(x, fs, env = parent.frame()) {
  f <- tempfile(fileext = ".wav")
  withr::defer(unlink(f), envir = env)
  superassp:::.write_wav_file(f, pmin(pmax(x, -1), 1 - 2^-20) * 2^31, fs, channels = 1)
  f
}

test_that("trk_formant_cgdzp function attributes are set (g)", {
  expect_equal(attr(trk_formant_cgdzp, "ext"), "cgf")
  expect_equal(attr(trk_formant_cgdzp, "tracks"), paste0("F", 1:5))
  expect_equal(attr(trk_formant_cgdzp, "outputType"), "SSFF")
  expect_equal(attr(trk_formant_cgdzp, "nativeFiletypes"), character())
})

test_that("trk_formant_cgdzp == direct covarepr call, tracks and attributes (a, c)", {
  skip_if_not_installed("covarepr", "0.3.0")
  ids <- cg_cases()
  expect_gte(length(ids), 8L)
  for (id in ids) {
    s <- vq_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    w <- cg_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
    d <- cg_quiet(covarepr::cvp_formant_cgdzp(w$x, w$fs, 30, 10))
    got <- cg_quiet(trk_formant_cgdzp(s$file, s$begin, s$end, verbose = FALSE))
    expect_s3_class(got, "AsspDataObj")
    expect_identical(names(got), paste0("F", 1:5), info = id)
    for (k in 1:5) {
      expect_identical(as.numeric(got[[k]]), as.numeric(d$formantPeaks[, k]), info = paste(id, "F", k))
      expect_equal(ncol(got[[k]]), 1L)
    }
    expect_identical(attr(got, "trackFormats"), rep("INT16", 5L), info = id)
    # frame time convention: 10 ms grid, first frame centre at begin + t_analysis[1]; zeros stay zeros
    expect_equal(attr(got, "sampleRate"), 1 / median(diff(d$t_analysis)), info = id)
    expect_equal(attr(got, "sampleRate"), 100, tolerance = 0.01, info = id)
    expect_equal(attr(got, "startTime"), s$begin + d$t_analysis[1], tolerance = 1e-12, info = id)
    expect_equal(attr(got, "origFreq"), w$fs, info = id)
    expect_equal(attr(got, "endRecord"), length(d$t_analysis), info = id)
    expect_false(anyNA(got$F1), info = id)
  }
})

test_that("trk_formant_cgdzp equals MATLAB COVAREP exactly (b)", {
  skip_if_not_installed("covarepr", "0.3.0")
  # covarepr's own test asserts whole-Hz formant values identical to MATLAB and t_analysis at the
  # default tolerance; there is no looser bound for this function.
  ids <- cg_cases()
  expect_gte(length(ids), 8L)
  for (id in ids) {
    s <- vq_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    got <- cg_quiet(trk_formant_cgdzp(s$file, s$begin, s$end, verbose = FALSE))
    e <- read_golden(id, "cgdzp_formants"); tt <- read_golden(id, "cgdzp_t")
    e <- matrix(e, nrow = length(tt))
    expect_identical(nrow(got$F1), length(tt), info = id)
    for (k in 1:5) expect_identical(as.numeric(got[[k]]), as.numeric(e[, k]), info = paste(id, "F", k))
    expect_equal(attr(got, "startTime"), s$begin + tt[1], tolerance = 1e-12, info = id)
  }
})

test_that("frame parameters change the grid; windowing equals covarepr on the window (c, d)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1()
  skip_if(f == "" || !file.exists(f), "input not found")
  r10 <- cg_quiet(trk_formant_cgdzp(f, 0, 1, frameSize = 30, frameShift = 10, verbose = FALSE))
  r5 <- cg_quiet(trk_formant_cgdzp(f, 0, 1, frameSize = 40, frameShift = 5, verbose = FALSE))
  expect_gt(nrow(r5$F1), nrow(r10$F1))
  # the shift is a whole number of samples (221 at 44.1 kHz), so the rate is fs / 221, not exactly 200
  expect_equal(attr(r5, "sampleRate"), 44100 / 221, tolerance = 1e-3)
  expect_equal(attr(r5, "startTime"), 0.020, tolerance = 1e-3)   # centre of a 40 ms window
  win <- cg_quiet(trk_formant_cgdzp(f, beginTime = 1, endTime = 1.5, verbose = FALSE))
  w <- cg_quiet(.cvp_load_wave(f, 1, 1.5, fn = "t"))
  d <- cg_quiet(covarepr::cvp_formant_cgdzp(w$x, w$fs, 30, 10))
  expect_equal(attr(win, "startTime"), 1 + d$t_analysis[1], tolerance = 1e-12)
  expect_identical(as.numeric(win$F2), as.numeric(d$formantPeaks[, 2]))
})

test_that("multiple files keep their slots; toFile writes SSFF that reads back (d, f)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1()
  skip_if(f == "" || !file.exists(f), "input not found")
  res <- cg_quiet(trk_formant_cgdzp(c(f, f), beginTime = c(0, 1), endTime = c(0.5, 1.5), verbose = FALSE))
  expect_length(res, 2L)
  expect_s3_class(res[[1]], "AsspDataObj")
  expect_equal(attr(res[[2]], "startTime") - attr(res[[1]], "startTime"), 1, tolerance = 1e-9)

  out <- tempfile(); dir.create(out); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  n <- cg_quiet(trk_formant_cgdzp(f, 0, 0.5, toFile = TRUE, outputDirectory = out, verbose = FALSE))
  expect_identical(as.integer(n), 1L)
  p <- file.path(out, sub("\\.wav$", ".cgf", basename(f)))
  expect_true(file.exists(p))
  back <- read_ssff(p)
  for (k in 1:5) expect_equal(as.numeric(back[[k]]), as.numeric(res[[1]][[k]]), tolerance = 1e-12)
  expect_equal(attr(back, "startTime"), attr(res[[1]], "startTime"), tolerance = 1e-9)
})

test_that("failures give a warning and a NULL slot, the batch continues (e)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1()
  skip_if(f == "" || !file.exists(f), "input not found")
  short <- cg_wav(0.1 * stats::rnorm(200), 16000)          # shorter than one 30 ms frame (480 samples)
  msgs <- character()
  res <- withCallingHandlers(
    trk_formant_cgdzp(c(short, f), 0, 0.5, verbose = FALSE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_equal(sum(grepl("skipped", msgs)), 1L)
  expect_true(any(grepl("shorter than one analysis frame", msgs)))
  expect_length(res, 2L)
  expect_null(res[[1]])
  expect_s3_class(res[[2]], "AsspDataObj")
  out <- tempfile(); dir.create(out); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  expect_warning(
    n <- trk_formant_cgdzp(c(short, f), 0, 0.5, toFile = TRUE, outputDirectory = out, verbose = FALSE),
    "skipped")
  expect_identical(as.integer(n), 1L)
})

test_that("arguments are validated before any file is processed", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1()
  skip_if(f == "" || !file.exists(f), "input not found")
  expect_error(trk_formant_cgdzp(f, frameSize = -1, verbose = FALSE), "frameSize")
  expect_error(trk_formant_cgdzp(f, frameShift = 0, verbose = FALSE), "frameShift")
  expect_error(trk_formant_cgdzp(character(0), verbose = FALSE), "No input files")
  expect_error(trk_formant_cgdzp(file.path(tempdir(), "no-such.wav"), verbose = FALSE), "do not exist")
})

test_that("stereo input uses channel 1 with a warning", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- vq_case_source("stereo_22k")
  skip_if(!file.exists(s$file), "input not found")
  f <- tempfile(fileext = ".wav"); file.copy(s$file, f); on.exit(unlink(f), add = TRUE)
  expect_warning(trk_formant_cgdzp(f, s$begin, s$end, verbose = FALSE), "2 channels")
})
