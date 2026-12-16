# trk_pitch_srh(): SRH via covarepr (recipe a-g, Task 4)

srh_case_source <- function(id) {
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
srh_cases <- function() {
  d <- list.dirs(test_path("golden", "covarep"), recursive = FALSE, full.names = FALSE)
  d[file.exists(file.path(test_path("golden", "covarep"), d, "srh_F0s.bin"))]
}
# Exact mono 32-bit PCM writer (no int16 narrowing) for building inputs.
srh_write_wav32 <- function(path, x, fs) {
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
# Input the MATLAB goldens were computed on: polarity * x. Polarity +1 cases run
# from the source file with its window; -1 cases from an exactly inverted copy.
srh_golden_input <- function(id, env = parent.frame()) {
  s <- srh_case_source(id)
  if (!file.exists(s$file)) return(NULL)
  if (read_golden(id, "polarity") == 1) return(list(file = s$file, begin = s$begin, end = s$end))
  w <- .cvp_load_wave(s$file, s$begin, s$end, fn = "t")
  f <- tempfile(fileext = ".wav")
  srh_write_wav32(f, -w$x, w$fs)
  withr::defer(unlink(f), envir = env)
  list(file = f, begin = 0, end = 0)
}
# Mute only the expected informational warnings (unvoiced input, untabulated rate).
srh_quiet <- function(expr) withCallingHandlers(expr, warning = function(w) {
  if (grepl("no voiced frames|no tabulated filter|channel 1 only", conditionMessage(w))) invokeRestart("muffleWarning")
})
srh_a1 <- function() system.file("samples", "sustained", "a1.wav", package = "superassp")

test_that("trk_pitch_srh == direct covarepr call on the loader output (a)", {
  skip_if_not_installed("covarepr")
  expect_gte(length(srh_cases()), 8L)
  for (id in srh_cases()) {
    s <- srh_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    w <- .cvp_load_wave(s$file, s$begin, s$end, fn = "t")
    d <- srh_quiet(covarepr::cvp_pitch_srh(w$x, w$fs, 50, 500, 10))
    got <- srh_quiet(trk_pitch_srh(s$file, s$begin, s$end, verbose = FALSE))
    expect_identical(as.numeric(got$f0), as.numeric(d$F0s * d$VUVDecisions), info = id)
    expect_identical(as.numeric(got$vad), as.numeric(d$VUVDecisions), info = id)
    expect_identical(as.numeric(got$srh), as.numeric(d$SRHVal), info = id)
  }
})

test_that("trk_pitch_srh matches MATLAB COVAREP: F0/VUV exact, SRHVal within bound (b)", {
  skip_if_not_installed("covarepr")
  expect_gte(length(srh_cases()), 8L)
  for (id in srh_cases()) {
    inp <- srh_golden_input(id)
    expect_false(is.null(inp), info = paste("input not found for", id))
    if (is.null(inp)) next
    got <- srh_quiet(trk_pitch_srh(inp$file, inp$begin, inp$end, verbose = FALSE))
    vuv <- read_golden(id, "srh_VUV")
    expect_parity(as.numeric(got$vad), vuv, rel = 0, abs = 0, label = paste(id, "VUV"))
    expect_parity(as.numeric(got$f0), read_golden(id, "srh_F0s") * vuv, rel = 0, abs = 0,
                  label = paste(id, "F0"))
    expect_bound(as.numeric(got$srh), read_golden(id, "srh_SRHVal"), "srh", case = id)
  }
})

test_that("frame times: startTime = beginTime + first frame centre, rate = 1000/windowShift (c)", {
  skip_if_not_installed("covarepr")
  expect_gte(length(srh_cases()), 8L)
  for (id in srh_cases()) {
    inp <- srh_golden_input(id)
    if (is.null(inp)) next
    got <- srh_quiet(trk_pitch_srh(inp$file, inp$begin, inp$end, verbose = FALSE))
    tm <- read_golden(id, "srh_time")
    expect_equal(start_time(got), inp$begin + tm[1], tolerance = 1e-12, info = id)
    expect_equal(sample_rate(got), 100, info = id)
    t_i <- start_time(got) - inp$begin + (seq_along(tm) - 1) / sample_rate(got)
    expect_equal(t_i, tm, tolerance = 1e-9, info = id)
  }
  f <- srh_a1(); skip_if(f == "", "Test file not found")
  expect_equal(start_time(trk_pitch_srh(f, verbose = FALSE)), 0.05, tolerance = 1e-12)
  expect_equal(start_time(trk_pitch_srh(f, beginTime = 0.3, endTime = 1, verbose = FALSE)), 0.35,
               tolerance = 1e-12)
})

test_that("beginTime/endTime window the signal sample-accurately (d)", {
  skip_if_not_installed("covarepr")
  f <- srh_a1(); skip_if(f == "", "Test file not found")
  w <- .cvp_load_wave(f, 1.2, 1.9, fn = "t")
  d <- covarepr::cvp_pitch_srh(w$x, w$fs, 50, 500, 10)
  got <- trk_pitch_srh(f, 1.2, 1.9, verbose = FALSE)
  expect_identical(as.numeric(got$f0), as.numeric(d$F0s * d$VUVDecisions))
  expect_equal(start_time(got), 1.2 + d$time[1], tolerance = 1e-12)
  full <- trk_pitch_srh(f, verbose = FALSE)
  expect_lt(n_records(got), n_records(full))
  # per-file windows
  two <- trk_pitch_srh(c(f, f), beginTime = c(0, 1.2), endTime = c(0, 1.9), verbose = FALSE)
  expect_length(two, 2L)
  expect_equal(n_records(two[[1]]), n_records(full))
  expect_equal(n_records(two[[2]]), n_records(got))
})

test_that("8 kHz input is not resampled; windowShift = 5 doubles the rate", {
  skip_if_not_installed("covarepr")
  s <- srh_case_source("a1_8k")
  expect_true(file.exists(s$file))
  r10 <- trk_pitch_srh(s$file, verbose = FALSE)
  r5 <- trk_pitch_srh(s$file, windowShift = 5, verbose = FALSE)
  expect_equal(attr(r10, "origFreq"), 8000)
  expect_equal(attr(r5, "origFreq"), 8000)
  expect_equal(sample_rate(r10), 100)
  expect_equal(sample_rate(r5), 200)
  expect_gt(n_records(r5), 1.9 * n_records(r10))
  w <- .cvp_load_wave(s$file, fn = "t")
  d <- covarepr::cvp_pitch_srh(w$x, w$fs, 50, 500, 5)
  expect_identical(as.numeric(r5$srh), as.numeric(d$SRHVal))
})

test_that("minF/maxF are forwarded", {
  skip_if_not_installed("covarepr")
  f <- srh_a1(); skip_if(f == "", "Test file not found")
  w <- .cvp_load_wave(f, fn = "t")
  d <- covarepr::cvp_pitch_srh(w$x, w$fs, 80, 300, 10)
  got <- trk_pitch_srh(f, minF = 80, maxF = 300, verbose = FALSE)
  expect_identical(as.numeric(got$srh), as.numeric(d$SRHVal))
  expect_error(trk_pitch_srh(f, minF = 300, maxF = 80, verbose = FALSE), "minF")
  expect_error(trk_pitch_srh(f, windowShift = 0, verbose = FALSE), "windowShift")
})

test_that("failures warn and the batch continues (e)", {
  skip_if_not_installed("covarepr")
  good <- srh_a1(); skip_if(good == "", "Test file not found")
  short <- tempfile(fileext = ".wav"); silent <- tempfile(fileext = ".wav")
  on.exit(unlink(c(short, silent)), add = TRUE)
  srh_write_wav32(short, 0.1 * sin(2 * pi * 150 * (0:799) / 16000), 16000)  # 50 ms
  srh_write_wav32(silent, rep(0, 16000), 16000)
  expect_warning(r <- trk_pitch_srh(c(short, good), verbose = FALSE), "skipped")
  expect_null(r[[1]])
  expect_s3_class(r[[2]], "AsspDataObj")
  # window past EOF
  expect_warning(r2 <- trk_pitch_srh(c(good, good), beginTime = c(0, 100), endTime = c(0, 101),
                                     verbose = FALSE), "skipped")
  expect_s3_class(r2[[1]], "AsspDataObj")
  expect_null(r2[[2]])
  # silence: must not crash; yields a result with no voiced frames (or a warned skip)
  expect_warning(r3 <- trk_pitch_srh(c(silent, good), verbose = FALSE), "no voiced frames")
  expect_length(r3, 2L)
  expect_s3_class(r3[[1]], "AsspDataObj")
  expect_true(all(r3[[1]]$vad == 0))
  expect_true(all(r3[[1]]$f0 == 0))
  expect_s3_class(r3[[2]], "AsspDataObj")
  # multi-file results keep one slot per input, NULL for failures
  r4 <- suppressWarnings(trk_pitch_srh(c(short, good, short), verbose = FALSE))
  expect_length(r4, 3L)
  expect_identical(vapply(r4, is.null, NA), c(TRUE, FALSE, TRUE))
  # toFile counts only successes
  out <- tempfile(); dir.create(out); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  fs <- file.path(out, c("short.wav", "good.wav"))
  file.copy(c(short, good), fs)
  n <- suppressWarnings(trk_pitch_srh(fs, toFile = TRUE, verbose = FALSE))
  expect_equal(n, 1L)
  expect_true(file.exists(file.path(out, "good.srh")))
  expect_false(file.exists(file.path(out, "short.srh")))
})

test_that("12 kHz input works and raises no untabulated-rate warning (covarepr SRH has none)", {
  skip_if_not_installed("covarepr")
  s <- srh_case_source("vowel_12k")
  skip_if(!file.exists(s$file), "input not found")
  f <- tempfile(fileext = ".wav"); on.exit(unlink(f), add = TRUE)
  file.copy(s$file, f)
  msgs <- character()
  run <- function() withCallingHandlers(
    trk_pitch_srh(f, verbose = FALSE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  hit <- function() sum(grepl("parity with MATLAB COVAREP is not established", msgs, ignore.case = TRUE))
  r <- run()
  expect_s3_class(r, "AsspDataObj")
  run()
  expect_equal(length(msgs), 0L)
  expect_equal(hit(), 0L)
})

test_that("toFile = TRUE round-trips through read_ssff (f)", {
  skip_if_not_installed("covarepr")
  f <- srh_a1(); skip_if(f == "", "Test file not found")
  out <- tempfile(); dir.create(out); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  mem <- trk_pitch_srh(f, beginTime = 0.5, endTime = 1.5, verbose = FALSE)
  n <- trk_pitch_srh(f, beginTime = 0.5, endTime = 1.5, toFile = TRUE, outputDirectory = out,
                     verbose = FALSE)
  expect_equal(n, 1L)
  p <- file.path(out, "a1.srh")
  expect_true(file.exists(p))
  back <- read_ssff(p)
  expect_equal(track_names(back), c("f0", "vad", "srh"))
  expect_equal(as.numeric(back$f0), as.numeric(mem$f0))
  expect_equal(as.numeric(back$vad), as.numeric(mem$vad))
  expect_equal(as.numeric(back$srh), as.numeric(mem$srh))
  expect_equal(sample_rate(back), 100)
  expect_equal(start_time(back), start_time(mem), tolerance = 1e-9)
  expect_equal(attr(back, "origFreq"), attr(mem, "origFreq"))
  expect_equal(unname(track_formats(back)), rep("REAL64", 3L))
})

test_that("trk_pitch_srh attributes (g)", {
  expect_equal(attr(trk_pitch_srh, "ext"), "srh")
  expect_equal(attr(trk_pitch_srh, "tracks"), c("f0", "vad", "srh"))
  expect_equal(attr(trk_pitch_srh, "outputType"), "SSFF")
  expect_true(all(c("wav", "flac", "mp3") %in% attr(trk_pitch_srh, "nativeFiletypes")))
  expect_true(all(c("toFile", "explicitExt", "outputDirectory", "windowShift") %in%
                    names(formals(trk_pitch_srh))))
})

test_that("trk_pitch_srh aborts with an install hint without covarepr", {
  testthat::local_mocked_bindings(covarepr_available = function() FALSE)
  expect_error(trk_pitch_srh("x.wav"), "covarepr")
})
