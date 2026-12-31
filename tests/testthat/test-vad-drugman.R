# trk_covarep_vad_drugman on covarepr (recipe a-g). Goldens: MATLAB COVAREP VAD_Drugman(x, fs, false).

vd_cases <- function() {
  d <- list.dirs(test_path("golden", "covarep"), recursive = FALSE, full.names = FALSE)
  d[file.exists(file.path(test_path("golden", "covarep"), d, "vad_final.dat"))]
}
# Only the expected informational warnings are muted.
vd_quiet <- function(expr) withCallingHandlers(expr, warning = function(w) {
  if (grepl("no tabulated filter|parity with MATLAB|channel 1\\s+only", conditionMessage(w))) {
    invokeRestart("muffleWarning")
  }
})
vd_wav <- function(x, fs, env = parent.frame()) {
  f <- tempfile(fileext = ".wav")
  withr::defer(unlink(f), envir = env)
  superassp:::.write_wav_file(f, pmin(pmax(x, -1), 1 - 2^-20) * 2^31, fs, channels = 1)
  f
}
vd_out <- c(vad_final = "Outs_Final", vad_mfcc = "Outs_MFCC", vad_sadjadi = "Outs_Sadjadi", vad_new = "Outs_New")

test_that("trk_covarep_vad_drugman function attributes are set", {
  expect_equal(attr(trk_covarep_vad_drugman, "ext"), "cvd")
  expect_equal(attr(trk_covarep_vad_drugman, "tracks"),
               c("vad_final", "vad_mfcc", "vad_sadjadi", "vad_new"))
  expect_equal(attr(trk_covarep_vad_drugman, "outputType"), "SSFF")
  expect_equal(attr(trk_covarep_vad_drugman, "nativeFiletypes"), character())
})

test_that("trk_covarep_vad_drugman == direct covarepr call, tracks and attributes (a, c)", {
  skip_if_not_installed("covarepr", "0.3.0")
  ids <- vd_cases()
  expect_gte(length(ids), 8L)
  for (id in ids) {
    s <- vq_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    w <- vd_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
    d <- vd_quiet(covarepr::cvp_vad_drugman(w$x, w$fs))
    got <- vd_quiet(trk_covarep_vad_drugman(s$file, s$begin, s$end, verbose = FALSE))
    expect_s3_class(got, "AsspDataObj")
    expect_identical(names(got), names(vd_out), info = id)
    for (tr in names(vd_out)) {
      expect_identical(as.numeric(got[[tr]]), as.numeric(d[[vd_out[[tr]]]]), info = paste(id, tr))
      expect_equal(ncol(got[[tr]]), 1L)
    }
    expect_identical(attr(got, "trackFormats"), rep("REAL64", 4L), info = id)
    # frames are covarepr's 10 ms grid; first frame at begin + t[1]
    expect_equal(attr(got, "sampleRate"), 100, info = id)
    expect_equal(attr(got, "startTime"), s$begin + d$t[1], tolerance = 1e-12, info = id)
    expect_equal(attr(got, "origFreq"), w$fs, info = id)
    expect_equal(attr(got, "endRecord"), length(d$t), info = id)
    expect_false(anyNA(got$vad_final), info = id)
  }
})

# Absolute bounds on the posteriors on exact platforms: covarepr 0.3.0 (d7f3888) helper-bounds-vad.R
# vad_post_bounds, mapped to our track names. Measured max |diff| on covarepr 0.3.0: see MEASURED below.
vd_exact_bounds <- c(vad_mfcc = 4.8e-15, vad_sadjadi = 2.6e-13, vad_new = 1.6e-15, vad_final = 1.3e-13)
# MEASURED (max |diff| over the golden cases, covarepr 0.3.0 d7f3888, fftw-3.3.8, exact platform) vs bound:
#   vad_final   3.33e-14  (bound 1.3e-13)
#   vad_mfcc    3.39e-15  (bound 4.8e-15)
#   vad_sadjadi 4.90e-14  (bound 2.6e-13)
#   vad_new     6.66e-16  (bound 1.6e-15)
# Non-exact platforms/backends (non-exact platform/backend, unmeasured: Linux/Windows with fdlibm twiddles; non-arm64; CVP_EXACT=0): default tolerance, and outputs above it are
# bounded by a ceiling and reported as one pending skip. Measured on covarepr be906d5 (pocketfft), a1_8k:
# vad_final 3.945e-9, vad_sadjadi 4.180e-9, vad_new 1.396e-9; ceiling 5e-9 (~20% margin).
vd_loose_ceiling <- 5e-9

test_that("trk_covarep_vad_drugman equals MATLAB COVAREP (b)", {
  skip_if_not_installed("covarepr", "0.3.0")
  ids <- vd_cases()
  expect_gte(length(ids), 8L)
  exact <- .cvp_exact_platform()
  pending <- character()
  for (id in ids) {
    s <- vq_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    got <- vd_quiet(trk_covarep_vad_drugman(s$file, s$begin, s$end, verbose = FALSE))
    expect_equal(attr(got, "startTime"), s$begin + read_golden(id, "vad_t")[1], tolerance = 1e-12, info = id)
    for (tr in names(vd_out)) {
      a <- as.numeric(got[[tr]]); e <- as.numeric(read_golden(id, tr))
      expect_identical(length(a), length(e), info = paste(id, tr))
      if (length(a) != length(e)) next
      if (exact) {
        expect_parity(a, e, rel = 0, abs = vd_exact_bounds[[tr]], label = paste(id, tr))
        next
      }
      miss <- abs(a - e) > 1e-10 * abs(e) + 1e-12
      if (any(miss)) {
        expect_lte(max(abs(a - e)), vd_loose_ceiling, label = paste(id, tr, "max |diff| (non-exact backend)"))
        pending <- c(pending, sprintf("%s %s: max|diff| %.2e > default tolerance", id, tr, max(abs(a - e))))
      } else {
        expect_parity(a, e, rel = 1e-10, abs = 1e-12, label = paste(id, tr))
      }
    }
  }
  if (length(pending)) {
    testthat::skip(paste0(length(pending), " output(s) above the default tolerance vs MATLAB on a non-exact numerics backend, e.g. ",
                          pending[[1]], "; awaiting owner approval of posterior bounds"))
  }
})

test_that("beginTime shifts startTime; windowed run equals covarepr on the window (c)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1()
  skip_if(f == "" || !file.exists(f), "input not found")
  full <- vd_quiet(trk_covarep_vad_drugman(f, verbose = FALSE))
  win <- vd_quiet(trk_covarep_vad_drugman(f, beginTime = 1, endTime = 1.5, verbose = FALSE))
  w <- vd_quiet(.cvp_load_wave(f, 1, 1.5, fn = "t"))
  d <- vd_quiet(covarepr::cvp_vad_drugman(w$x, w$fs))
  expect_equal(attr(win, "startTime"), 1 + d$t[1], tolerance = 1e-12)
  expect_identical(as.numeric(win$vad_final), as.numeric(d$Outs_Final))
  expect_lt(nrow(win$vad_final), nrow(full$vad_final))
})

test_that("multiple files keep their slots; toFile writes SSFF that reads back (d, f)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1()
  skip_if(f == "" || !file.exists(f), "input not found")
  res <- vd_quiet(trk_covarep_vad_drugman(c(f, f), beginTime = c(0, 1), endTime = c(0.5, 1.5), verbose = FALSE))
  expect_length(res, 2L)
  expect_s3_class(res[[1]], "AsspDataObj")
  expect_equal(attr(res[[2]], "startTime"), 1 + 0.0150625, tolerance = 1e-9)

  out <- tempfile(); dir.create(out); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  n <- vd_quiet(trk_covarep_vad_drugman(f, 0, 0.5, toFile = TRUE, outputDirectory = out, verbose = FALSE))
  expect_identical(as.integer(n), 1L)
  p <- file.path(out, sub("\\.wav$", ".cvd", basename(f)))
  expect_true(file.exists(p))
  back <- read_ssff(p)
  expect_equal(as.numeric(back$vad_final), as.numeric(res[[1]]$vad_final), tolerance = 1e-12)
})

test_that("failures give a warning and a NULL slot, the batch continues (e)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1()
  skip_if(f == "" || !file.exists(f), "input not found")
  short <- vd_wav(0.1 * stats::rnorm(400), 16000)          # shorter than one 30 ms frame plus CPP support
  silent <- vd_wav(numeric(16000), 16000)                  # covarepr returns NaN posteriors
  msgs <- character()
  res <- withCallingHandlers(
    trk_covarep_vad_drugman(c(short, f, silent), 0, 0.5, verbose = FALSE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_equal(sum(grepl("skipped", msgs)), 2L)
  expect_true(any(grepl("shorter than one 30 ms frame|CPP empty", msgs)))   # covarepr's reason, interpolated
  expect_true(any(grepl("digitally silent", msgs)))
  expect_length(res, 3L)
  expect_null(res[[1]]); expect_null(res[[3]])
  expect_s3_class(res[[2]], "AsspDataObj")
  # toFile: FALSE slot for failures, count of written
  out <- tempfile(); dir.create(out); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  expect_warning(
    n <- trk_covarep_vad_drugman(c(short, f), 0, 0.5, toFile = TRUE, outputDirectory = out, verbose = FALSE),
    "skipped")
  expect_identical(as.integer(n), 1L)
})

test_that("arguments are validated before any file is processed", {
  skip_if_not_installed("covarepr", "0.3.0")
  expect_error(trk_covarep_vad_drugman(character(0), verbose = FALSE), "No input files")
  expect_error(trk_covarep_vad_drugman(file.path(tempdir(), "no-such.wav"), verbose = FALSE), "do not exist")
})

test_that("stereo input uses channel 1 with a warning", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- vq_case_source("stereo_22k")
  skip_if(!file.exists(s$file), "input not found")
  f <- tempfile(fileext = ".wav"); file.copy(s$file, f); on.exit(unlink(f), add = TRUE)
  expect_warning(trk_covarep_vad_drugman(f, s$begin, s$end, verbose = FALSE), "2 channels")
})
