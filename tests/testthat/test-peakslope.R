# trk_peakslope on covarepr (recipe a-g). Fixtures/helpers: helper-covarepr.R, helper-covarepr-vq.R.

ps_cases <- function() {
  d <- list.dirs(test_path("golden", "covarep"), recursive = FALSE, full.names = FALSE)
  d[file.exists(file.path(test_path("golden", "covarep"), d, "peakslope.dat"))]
}
ps_quiet <- vq_quiet
ps_silent_wav <- function(env = parent.frame()) {
  f <- tempfile(fileext = ".wav")
  withr::defer(unlink(f), envir = env)
  superassp:::.write_wav_file(f, rep(0, 16000), 16000, channels = 1)
  f
}

test_that("trk_peakslope == direct covarepr call on the loader output (a, c)", {
  skip_if_not_installed("covarepr")
  ids <- ps_cases()
  expect_gte(length(ids), 8L)
  for (id in ids) {
    s <- vq_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    w <- ps_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
    d <- ps_quiet(covarepr::cvp_peakslope(w$x, w$fs))
    got <- ps_quiet(trk_peakslope(s$file, s$begin, s$end, verbose = FALSE))
    expect_s3_class(got, "AsspDataObj")
    expect_named(got, "peakslope")
    expect_identical(as.numeric(got$peakslope), as.numeric(d[, "slope"]), info = id)
    expect_identical(n_records(got), nrow(d), info = id)
    # (c) startTime = window start + time of the first frame (centre of the first 40 ms frame)
    expect_equal(attr(got, "startTime"), s$begin + unname(d[1, "time"]), tolerance = 1e-12, info = id)
    expect_equal(attr(got, "sampleRate"), 1 / median(diff(d[, "time"])), info = id)
    expect_equal(attr(got, "sampleRate"), w$fs / round(0.01 * w$fs), tolerance = 0.01, info = id)
    expect_equal(attr(got, "origFreq"), w$fs, info = id)
  }
})

test_that("trk_peakslope equals MATLAB COVAREP peakslope (b, c)", {
  skip_if_not_installed("covarepr")
  ids <- ps_cases()
  expect_gte(length(ids), 8L)
  for (id in ids) {
    inp <- vq_golden_input(id)
    expect_false(is.null(inp), info = paste("input not found for", id))
    if (is.null(inp)) next
    got <- ps_quiet(trk_peakslope(inp$file, inp$begin, inp$end, verbose = FALSE))
    g <- read_golden(id, "peakslope")          # time column then slope column
    n <- length(g) / 2L
    expect_identical(n_records(got), as.integer(n), info = id)
    expect_parity(as.numeric(got$peakslope), g[n + seq_len(n)], rel = 1e-10, abs = 1e-12,
                  label = paste(id, "peakslope"))
    # frame k is centred at time[k]: startTime + (k - 1) / 100 follows MATLAB's times to one sample
    fs <- attr(got, "origFreq")
    t_trk <- attr(got, "startTime") - inp$begin + (seq_len(n) - 1) / attr(got, "sampleRate")
    expect_lte(max(abs(t_trk - g[seq_len(n)])), 1 / fs + 1e-12, label = paste(id, "frame times"))
  }
})

test_that("peakslope does not depend on signal polarity", {
  skip_if_not_installed("covarepr")
  s <- vq_case_source("vowel_16k")
  w <- .cvp_load_wave(s$file, fn = "t")
  expect_equal(covarepr::cvp_peakslope(-w$x, w$fs), covarepr::cvp_peakslope(w$x, w$fs))
})

test_that("trk_peakslope windowing follows the loader window (d)", {
  skip_if_not_installed("covarepr")
  a1 <- vq_a1(); skip_if(a1 == "", "Test file not found")
  win <- trk_peakslope(a1, beginTime = 1, endTime = 2, verbose = FALSE)
  w <- .cvp_load_wave(a1, 1, 2, fn = "t")
  d <- covarepr::cvp_peakslope(w$x, w$fs)
  expect_identical(as.numeric(win$peakslope), as.numeric(d[, "slope"]))
  expect_equal(attr(win, "startTime"), 1.02, tolerance = 1e-9)   # D6: times are relative to the window, startTime adds beginTime
  full <- trk_peakslope(a1, verbose = FALSE)
  expect_lt(n_records(win), n_records(full))
  expect_equal(attr(full, "startTime"), 0.02, tolerance = 1e-9)
  expect_equal(signal_duration(full), 4, tolerance = 0.02)
  # a window past the end selects nothing: warning + NULL
  expect_warning(r <- trk_peakslope(a1, beginTime = 99, verbose = FALSE), "skipped")
  expect_null(r)
})

test_that("silent input gives slope 0; failures warn and the batch continues (e)", {
  skip_if_not_installed("covarepr")
  a1 <- vq_a1(); skip_if(a1 == "", "Test file not found")
  silent <- ps_silent_wav()
  r0 <- trk_peakslope(silent, verbose = FALSE)
  expect_true(n_records(r0) > 0)
  expect_true(all(r0$peakslope == 0))

  tiny <- tempfile(fileext = ".wav"); on.exit(unlink(tiny), add = TRUE)
  superassp:::.write_wav_file(tiny, rep(0.1, 100), 16000, channels = 1)   # shorter than one 40 ms frame
  bad <- tempfile(fileext = ".wav"); writeLines("not audio", bad); on.exit(unlink(bad), add = TRUE)
  warns <- character()
  r <- withCallingHandlers(
    trk_peakslope(c(tiny, a1, bad), verbose = FALSE),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }
  )
  expect_length(r, 3L)
  expect_null(r[[1]]); expect_null(r[[3]])
  expect_s3_class(r[[2]], "AsspDataObj")
  expect_equal(sum(grepl("skipped", warns)), 2L)
  expect_true(any(grepl("shorter than one 40 ms frame", warns)))
})

test_that("arguments are validated before any file is processed", {
  skip_if_not_installed("covarepr")
  expect_error(trk_peakslope(character()), "No input files")
  expect_error(trk_peakslope(tempfile(fileext = ".wav")), "do not exist")
})

test_that("trk_peakslope writes SSFF and reports the count (f)", {
  skip_if_not_installed("covarepr")
  a1 <- vq_a1(); skip_if(a1 == "", "Test file not found")
  out <- withr::local_tempdir()
  file.copy(a1, out)
  f <- file.path(out, "a1.wav")
  res <- trk_peakslope(f, verbose = FALSE)
  n <- trk_peakslope(f, toFile = TRUE, verbose = FALSE)
  expect_identical(n, 1L)
  back <- read_ssff(file.path(out, "a1.psl"))
  expect_equal(attr(back, "sampleRate"), 100)
  expect_identical(attr(back, "trackFormats"), "REAL32")
  expect_equal(attr(back, "startTime"), attr(res, "startTime"), tolerance = 1e-9)
  expect_equal(unclass(back$peakslope), unclass(res$peakslope), ignore_attr = TRUE, tolerance = 1e-6)
  # explicitExt / outputDirectory
  out2 <- withr::local_tempdir()
  expect_identical(trk_peakslope(f, toFile = TRUE, explicitExt = "xps", outputDirectory = out2, verbose = FALSE), 1L)
  expect_true(file.exists(file.path(out2, "a1.xps")))
})

test_that("trk_peakslope function attributes are set (g)", {
  expect_equal(attr(trk_peakslope, "ext"), "psl")
  expect_equal(attr(trk_peakslope, "tracks"), "peakslope")
  expect_equal(attr(trk_peakslope, "outputType"), "SSFF")
  expect_identical(attr(trk_peakslope, "nativeFiletypes"), character())
})

test_that("trk_peakslope aborts with an install hint without covarepr", {
  testthat::local_mocked_bindings(covarepr_available = function() FALSE)
  expect_error(trk_peakslope("x.wav"), "covarepr")
})
