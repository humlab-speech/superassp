# trk_covarep_creak on covarepr (recipe a-g + D7 segmentation).
# MATLAB parity is exact only below 10000 samples (QUIRKS.md: filtfilt); for longer signals
# no MATLAB claim is made here (the delta on a long file is reported in the migration report).

cr_cases <- function() {
  d <- list.dirs(test_path("golden", "covarep"), recursive = FALSE, full.names = FALSE)
  d[file.exists(file.path(test_path("golden", "covarep"), d, "creak_pp.dat"))]
}
cr_tab_rates <- c(8000, 11025, 16000, 22050, 32000, 44100, 48000, 96000)
# Only the expected informational warnings are muted.
cr_quiet <- function(expr) withCallingHandlers(expr, warning = function(w) {
  if (grepl("creak band-pass filter is unstable|no tabulated filter|parity with MATLAB|channel 1\\s+only",
            conditionMessage(w))) invokeRestart("muffleWarning")
})
cr_direct <- function(w) cr_quiet(covarepr::cvp_detect_creaky_voice(w$x, w$fs))
cr_wav <- function(x, fs, env = parent.frame()) {
  f <- tempfile(fileext = ".wav")
  withr::defer(unlink(f), envir = env)
  superassp:::.write_wav_file(f, pmin(pmax(x, -1), 1 - 2^-20) * 2^31, fs, channels = 1)  # takes s32 scale
  f
}
# Frame times implied by the sample numbers of a direct or segmented result
cr_expected_obj <- function(r, fs, begin = 0) {
  list(pp = as.numeric(r$creak_pp[, 1]), bin = as.numeric(r$creak_bin[, 1]),
       start = begin + r$creak_pp[1, 2] / fs)
}

test_that("trk_covarep_creak == direct covarepr call below 10000 samples (a, c)", {
  skip_if_not_installed("covarepr")
  ids <- cr_cases()
  expect_gte(length(ids), 8L)
  n_short <- 0L
  for (id in ids) {
    s <- vq_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    w <- cr_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
    if (length(w$x) >= 10000L) next
    n_short <- n_short + 1L
    e <- cr_expected_obj(cr_direct(w), w$fs, s$begin)
    got <- cr_quiet(trk_covarep_creak(s$file, s$begin, s$end, verbose = FALSE))
    expect_s3_class(got, "AsspDataObj")
    expect_named(got, c("creak_pp", "creak_bin"))
    expect_identical(as.numeric(got$creak_pp), e$pp, info = id)
    expect_identical(as.numeric(got$creak_bin), e$bin, info = id)
    # (c) frames at sample numbers round(i * 0.01 * fs): startTime = beginTime + sample[1] / fs
    expect_equal(attr(got, "startTime"), e$start, tolerance = 1e-12, info = id)
    expect_equal(attr(got, "sampleRate"), 100, info = id)
    expect_equal(attr(got, "origFreq"), w$fs, info = id)
    expect_identical(attr(got, "trackFormats"), c("REAL64", "REAL64"), info = id)
    expect_equal(attr(got, "startTime"), s$begin + 0.01, tolerance = 1e-12, info = id)
  }
  expect_gte(n_short, 4L)
})

test_that("trk_covarep_creak equals MATLAB COVAREP on the < 10000-sample cases (b)", {
  skip_if_not_installed("covarepr")
  ids <- cr_cases()
  expect_gte(length(ids), 8L)
  checked <- character()
  for (id in ids) {
    s <- vq_case_source(id)
    # parity is claimed only for signals below 10000 samples at a tabulated filter rate
    if (!(s$fs %in% cr_tab_rates) || (s$end > 0 && (s$end - s$begin) * s$fs >= 10000)) next
    inp <- vq_golden_input(id)
    expect_false(is.null(inp), info = paste("input not found for", id))
    if (is.null(inp)) next
    w <- cr_quiet(.cvp_load_wave(inp$file, inp$begin, inp$end, fn = "t"))
    if (length(w$x) >= 10000L) next
    got <- cr_quiet(trk_covarep_creak(inp$file, inp$begin, inp$end, verbose = FALSE))
    gp <- read_golden(id, "creak_pp"); gb <- read_golden(id, "creak_bin")
    expect_parity(as.numeric(got$creak_pp), gp[, 1], rel = 1e-10, abs = 1e-12, label = paste(id, "creak_pp"))
    expect_identical(as.numeric(got$creak_bin), gb[, 1], info = id)
    expect_equal(attr(got, "startTime"), gp[1, 2] / w$fs, tolerance = 1e-12, info = id)
    checked <- c(checked, id)
  }
  expect_true("creak_8k" %in% checked)
  expect_gte(length(checked), 3L)
})

test_that("segmentation: pieces tile the signal, are < 10000 samples and each equals a direct call (D7)", {
  skip_if_not_installed("covarepr")
  for (spec in list(c("vowel_16k", NA), c("a32b_win_44k_32", NA))) {
    id <- spec[1]
    s <- vq_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    w <- cr_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
    expect_gte(length(w$x), 10000L)
    seen <- list()
    rec <- function(x, fs) {
      r <- cr_quiet(covarepr::cvp_detect_creaky_voice(x, fs))
      seen[[length(seen) + 1L]] <<- list(x = x, r = r)
      r
    }
    r <- .cvp_creak_segmented(w$x, w$fs, rec)
    expect_gte(length(seen), 2L)
    expect_identical(unlist(lapply(seen, `[[`, "x")), w$x, info = id)      # contiguous, no overlap, no gap
    expect_true(all(vapply(seen, function(p) length(p$x), 1L) < 10000L), info = id)
    lens <- vapply(seen, function(p) length(p$x), 1L)
    expect_lte(max(lens) - min(lens), ceiling(w$fs / 100) + ceiling(w$fs / 100), label = paste(id, "piece sizes"))
    # each piece's output is covarepr's own output on that piece, sample numbers offset by the piece start
    start <- 0L; row <- 0L
    for (p in seen) {
      direct <- cr_quiet(covarepr::cvp_detect_creaky_voice(p$x, w$fs))
      m <- nrow(direct$creak_pp)
      idx <- row + seq_len(m)
      expect_identical(r$creak_pp[idx, 1], direct$creak_pp[, 1], info = id)
      expect_identical(r$creak_bin[idx, 1], direct$creak_bin[, 1], info = id)
      expect_identical(r$creak_pp[idx, 2], direct$creak_pp[, 2] + start, info = id)
      expect_identical(r$creak_bin[idx, 2], direct$creak_bin[, 2] + start, info = id)
      start <- start + length(p$x); row <- row + m
    }
    expect_identical(nrow(r$creak_pp), row)
    # monotone sample numbers on one continuous 10 ms grid, inside the signal
    sm <- r$creak_pp[, 2]
    expect_true(all(diff(sm) > 0), info = id)
    expect_lte(max(abs(diff(sm) - w$fs / 100)), 1, label = paste(id, "frame spacing"))
    expect_lte(max(sm), length(w$x))
    expect_identical(r$creak_pp[, 2], r$creak_bin[, 2])
  }
})

test_that("trk_covarep_creak segments by default and equals the segmented direct calls (D7, a, c)", {
  skip_if_not_installed("covarepr")
  s <- vq_case_source("vowel_16k")
  w <- cr_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
  r <- .cvp_creak_segmented(w$x, w$fs, function(x, fs) cr_quiet(covarepr::cvp_detect_creaky_voice(x, fs)))
  e <- cr_expected_obj(r, w$fs)
  got <- cr_quiet(trk_covarep_creak(s$file, s$begin, s$end, verbose = FALSE))
  expect_identical(as.numeric(got$creak_pp), e$pp)
  expect_identical(as.numeric(got$creak_bin), e$bin)
  expect_equal(attr(got, "startTime"), 0.01, tolerance = 1e-12)
  expect_identical(n_records(got), nrow(r$creak_pp))
  expect_equal(n_records(got), floor(length(w$x) / 160))              # one frame per whole 10 ms
})

test_that("segment = FALSE == one direct call plus one filtfilt-parity warning (D7)", {
  skip_if_not_installed("covarepr")
  s <- vq_case_source("vowel_16k")
  w <- cr_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
  e <- cr_expected_obj(cr_direct(w), w$fs)
  warns <- character()
  got <- withCallingHandlers(
    trk_covarep_creak(s$file, s$begin, s$end, segment = FALSE, verbose = FALSE),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_identical(as.numeric(got$creak_pp), e$pp)
  expect_identical(as.numeric(got$creak_bin), e$bin)
  expect_equal(sum(grepl("not guaranteed to match COVAREP", warns)), 1L)
  expect_length(warns, 1L)
  # a signal below the limit is not affected by `segment`, and does not warn
  s8 <- vq_case_source("creak_8k")
  expect_no_warning(a <- trk_covarep_creak(s8$file, segment = FALSE, verbose = FALSE))
  b <- trk_covarep_creak(s8$file, segment = TRUE, verbose = FALSE)
  expect_identical(a$creak_pp, b$creak_pp)
  expect_error(trk_covarep_creak(s8$file, segment = NA), "segment")
  expect_error(trk_covarep_creak(s8$file, segment = "yes"), "segment")
})

test_that("segmentation handles a signal that is not a whole number of hops and odd rates", {
  skip_if_not_installed("covarepr")
  fake <- function(x, fs) {            # one frame per whole 10 ms, like covarepr
    m <- floor(length(x) / (fs / 100))
    s <- round(seq_len(m) * 0.01 * fs)
    list(creak_pp = cbind(seq_len(m) / 100, s), creak_bin = cbind(rep(0, m), s))
  }
  for (spec in list(c(16000, 25123), c(8000, 10000), c(44100, 31000), c(22050, 20001), c(96000, 40000))) {
    fs <- spec[1]; n <- spec[2]
    lens <- integer()
    f <- function(x, fs_) { lens <<- c(lens, length(x)); fake(x, fs_) }
    r <- .cvp_creak_segmented(rep(0.1, n), fs, f)
    expect_equal(sum(lens), n, info = paste(fs, n))
    expect_true(all(lens < 10000L), info = paste(fs, n))
    expect_true(all(diff(r$creak_pp[, 2]) > 0), info = paste(fs, n))
    expect_lte(max(abs(diff(r$creak_pp[, 2]) - fs / 100)), 1, label = paste(fs, n))
  }
})

test_that("windowing follows the loader window (d)", {
  skip_if_not_installed("covarepr")
  s <- vq_case_source("creak_8k")
  w <- cr_quiet(.cvp_load_wave(s$file, 0.1, 0.6, fn = "t"))
  expect_equal(length(w$x), 4000)
  e <- cr_expected_obj(cr_direct(w), w$fs, 0.1)
  got <- trk_covarep_creak(s$file, beginTime = 0.1, endTime = 0.6, verbose = FALSE)
  expect_identical(as.numeric(got$creak_pp), e$pp)
  expect_equal(attr(got, "startTime"), 0.11, tolerance = 1e-12)     # D6: begin + first frame (10 ms)
  expect_equal(n_records(got), 50)
  expect_warning(r <- trk_covarep_creak(s$file, beginTime = 99, verbose = FALSE), "skipped")
  expect_null(r)
})

test_that("rates of 22.05 kHz and above warn once per file; untabulated rates warn once (e)", {
  skip_if_not_installed("covarepr")
  s <- vq_case_source("stereo_22k")
  f <- tempfile(fileext = ".wav"); on.exit(unlink(f), add = TRUE)
  file.copy(s$file, f)
  msgs <- character()
  run <- function() withCallingHandlers(
    trk_covarep_creak(f, verbose = FALSE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  run(); run()
  expect_equal(sum(grepl("unstable at 22050 Hz", msgs)), 1L)
  # 12 kHz: no tabulated filter design
  s12 <- vq_case_source("vowel_12k")
  f12 <- tempfile(fileext = ".wav"); on.exit(unlink(f12), add = TRUE)
  file.copy(s12$file, f12)
  msgs <- character()
  withCallingHandlers(trk_covarep_creak(f12, verbose = FALSE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_equal(sum(grepl("no tabulated filter design for 12000 Hz", msgs)), 1L)
  expect_false(any(grepl("unstable", msgs)))
})

test_that("silent, too-short and unreadable inputs warn and the batch continues (e)", {
  skip_if_not_installed("covarepr")
  good <- vq_case_source("creak_8k")$file
  silent <- cr_wav(rep(0, 16000), 8000)
  tiny <- cr_wav(rep(0.1, 100), 8000)
  bad <- tempfile(fileext = ".wav"); writeLines("not audio", bad); on.exit(unlink(bad), add = TRUE)
  warns <- character()
  r <- withCallingHandlers(
    trk_covarep_creak(c(silent, good, tiny, bad), verbose = FALSE),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_length(r, 4L)
  expect_null(r[[1]]); expect_null(r[[3]]); expect_null(r[[4]])
  expect_s3_class(r[[2]], "AsspDataObj")
  expect_equal(sum(grepl("skipped", warns)), 3L)
  expect_true(any(grepl("power contour is all zero", warns)))        # covarepr's reason for silence
  expect_true(any(grepl("shorter than the zero-crossing frame", warns)))
})

test_that("arguments are validated before any file is processed", {
  skip_if_not_installed("covarepr")
  expect_error(trk_covarep_creak(character()), "No input files")
  expect_error(trk_covarep_creak(tempfile(fileext = ".wav")), "do not exist")
})

test_that("trk_covarep_creak writes SSFF and reports the count (f)", {
  skip_if_not_installed("covarepr")
  out <- withr::local_tempdir()
  f <- file.path(out, "c8.wav")
  file.copy(vq_case_source("creak_8k")$file, f)
  res <- trk_covarep_creak(f, verbose = FALSE)
  expect_identical(trk_covarep_creak(f, toFile = TRUE, verbose = FALSE), 1L)
  back <- read_ssff(file.path(out, "c8.crk"))
  expect_equal(attr(back, "sampleRate"), 100)
  expect_named(back, c("creak_pp", "creak_bin"))
  expect_equal(attr(back, "startTime"), attr(res, "startTime"), tolerance = 1e-9)
  expect_equal(unclass(back$creak_pp), unclass(res$creak_pp), ignore_attr = TRUE, tolerance = 1e-12)
  expect_equal(unclass(back$creak_bin), unclass(res$creak_bin), ignore_attr = TRUE)
  out2 <- withr::local_tempdir()
  expect_identical(trk_covarep_creak(f, toFile = TRUE, explicitExt = "xcr", outputDirectory = out2, verbose = FALSE), 1L)
  expect_true(file.exists(file.path(out2, "c8.xcr")))
})

test_that("trk_covarep_creak function attributes are set (g)", {
  expect_equal(attr(trk_covarep_creak, "ext"), "crk")
  expect_equal(attr(trk_covarep_creak, "tracks"), c("creak_pp", "creak_bin"))
  expect_equal(attr(trk_covarep_creak, "outputType"), "SSFF")
  expect_identical(attr(trk_covarep_creak, "nativeFiletypes"), character())
})

test_that("trk_covarep_creak aborts with an install hint without covarepr", {
  testthat::local_mocked_bindings(covarepr_available = function() FALSE)
  expect_error(trk_covarep_creak("x.wav"), "covarepr")
})

test_that("a digitally silent piece of a long signal gives zeros and one warning (D7 fix)", {
  skip_if_not_installed("covarepr")
  s <- vq_case_source("vowel_16k")
  w <- cr_quiet(.cvp_load_wave(s$file, fn = "t"))
  x <- c(w$x, w$x, w$x)                               # 48000 samples, 5 pieces
  hop <- 160
  x[16001:32000] <- 0                                  # silent middle stretch
  f <- cr_wav(x, 16000)
  seen <- list()
  rec <- function(xp, fs) { r <- cr_quiet(covarepr::cvp_detect_creaky_voice(xp, fs)); seen[[length(seen) + 1L]] <<- list(x = xp, r = r); r }
  r <- .cvp_creak_segmented(x, 16000, rec)
  # all pieces that were not silent equal direct calls on the piece
  for (p in seen) {
    d <- cr_quiet(covarepr::cvp_detect_creaky_voice(p$x, 16000))
    expect_identical(p$r$creak_pp, d$creak_pp)
  }
  sm <- r$creak_pp[, 2]
  expect_true(all(diff(sm) > 0))
  expect_lte(max(abs(diff(sm) - hop)), 1)
  expect_identical(r$creak_pp[, 2], r$creak_bin[, 2])
  expect_length(attr(r, "silent_start"), 1L)           # one piece lies fully inside 16001:32000
  z <- sm >= 20000 & sm <= 28000                       # inside the silent piece (about 19200-28800)
  expect_true(sum(z) > 40)
  expect_true(all(r$creak_pp[z, 1] == 0 & r$creak_bin[z, 1] == 0))
  expect_true(all(r$creak_pp[sm <= 8000, 1] > 0))     # a non-silent piece is not zeroed
  # through the wrapper: one warning naming the silent pieces, frames cover the whole file
  warns <- character()
  got <- withCallingHandlers(trk_covarep_creak(f, verbose = FALSE),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_s3_class(got, "AsspDataObj")
  expect_equal(sum(grepl("digitally silent piece", warns)), 1L)
  expect_identical(n_records(got), nrow(r$creak_pp))
  expect_identical(as.numeric(got$creak_pp), as.numeric(r$creak_pp[, 1]))
  expect_equal(n_records(got), floor(length(x) / hop))
})

test_that("a fully silent long file gives warning + NULL; other errors still propagate (D7 fix)", {
  skip_if_not_installed("covarepr")
  f <- cr_wav(rep(0, 30000), 16000)
  expect_warning(r <- trk_covarep_creak(f, verbose = FALSE), "skipped")
  expect_null(r)
  boom <- function(x, fs) stop("boom")
  expect_error(.cvp_creak_segmented(rnorm(30000), 16000, boom), "boom")
  # through the wrapper the same error becomes a skipped file
  testthat::local_mocked_bindings(.cvp_creak_segmented = function(...) stop("boom"))
  g <- cr_wav(rnorm(30000) * 0.1, 16000)
  expect_warning(r2 <- trk_covarep_creak(g, verbose = FALSE), "boom")
  expect_null(r2)
})

test_that("rates above 22.05 kHz (32 kHz) warn about the unstable band-pass (covarepr call mocked)", {
  skip_if_not_installed("covarepr")
  # The real call errors at 32 kHz on noise ("power contour is all zero or infinite": the unstable
  # band-pass), so the detector is replaced by a stand-in that returns a valid result.
  testthat::local_mocked_bindings(
    cvp_detect_creaky_voice = function(x, fs) {
      m <- floor(length(x) / (fs / 100)); smp <- round(seq_len(m) * 0.01 * fs)
      list(creak_pp = cbind(rep(0.5, m), smp), creak_bin = cbind(rep(1, m), smp))
    }, .package = "covarepr")
  f <- cr_wav(rnorm(8000) * 0.1, 32000)
  msgs <- character()
  got <- withCallingHandlers(trk_covarep_creak(f, verbose = FALSE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_equal(sum(grepl("unstable at 32000 Hz", msgs)), 1L)
  expect_s3_class(got, "AsspDataObj")
  expect_equal(n_records(got), 25)
})
