# trk_covarep_env_te on COVAREP's MCEP chain (COVAREP_feature_extraction.m): polarity -> SRH (0 -> 100 Hz) ->
# sin_analysis (harmonic, peak picking, dftlen 4096, spectra kept) -> cvp_mcep_te. The MATLAB golden
# (generate.m step 8b) covers the chain end to end on all nine cases; the fixed-spectrum env_te golden stays.

et_quiet <- function(expr) withCallingHandlers(expr, warning = function(w) {
  if (grepl("channel 1\\s+only|no tabulated filter design", conditionMessage(w))) invokeRestart("muffleWarning")
})
et_cases <- c("a1_8k", "a1_win_44k_16", "a32b_win_44k_32", "a64b_win_44k_24", "creak_8k",
              "noise_16k", "stereo_22k", "vowel_12k", "vowel_16k")
# Independent restatement of the chain, calling covarepr directly (no wrapper code)
et_ref <- function(x, fs, minF = 50, maxF = 500, hop = 10, order = 24) {
  x <- covarepr::cvp_polarity_reskew(x, fs) * x
  srh <- covarepr::cvp_pitch_srh(x, fs, minF, maxF, hop)
  f0 <- srh$F0s; f0[f0 == 0] <- 100
  fr <- covarepr::cvp_sin_analysis(x, fs, cbind(srh$time, f0),
          list(fharmonic = TRUE, use_ls = FALSE, dftlen = 4096, frames_keepspec = TRUE))$frames
  r <- covarepr::cvp_mcep_te(fr, fs, order)
  list(mcep = r$mcep, te = r$te_order, time = srh$time)
}

# MEASURED (max |wrapper - MATLAB R2025b| over the nine cases, mcep values up to ~10.2):
#   covarepr 0.3.0 (fftw-3.3.8, exact platform):    3.553e-15  -> bound 1e-14
#   covarepr be906d5 (0.2.x-era pocketfft; other platforms unmeasured): 9.744e-14 (vowel_16k) -> bound 5e-13
et_bound <- function() if (.cvp_exact_platform()) 1e-14 else 5e-13

test_that("trk_covarep_env_te function attributes are set", {
  expect_equal(attr(trk_covarep_env_te, "ext"), "ete")
  expect_equal(attr(trk_covarep_env_te, "tracks"), "mcep")
  expect_equal(attr(trk_covarep_env_te, "outputType"), "SSFF")
  expect_equal(attr(trk_covarep_env_te, "nativeFiletypes"), character())
})

test_that("cvp_env_te equals the MATLAB COVAREP golden on the fixed spectrum (b)", {
  skip_if_not_installed("covarepr", "0.3.0")
  S <- read_golden("vowel_16k", "env_te_S")
  E <- read_golden("vowel_16k", "env_te_E")
  expect_identical(dim(S), c(3L, 512L))
  r <- covarepr::cvp_env_te(S, 30, 513, 200, 2, 2)
  expect_parity(r$E, E, label = "vowel_16k env_te E")
  expect_identical(r$n, as.vector(read_golden("vowel_16k", "env_te_n")))
  expect_identical(file.size(test_path("golden", "covarep", "vowel_16k", "env_te_cc.dat")), 0)
  expect_identical(dim(r$cc), c(0L, 37L))
})

test_that("trk_covarep_env_te equals the MATLAB COVAREP MCEP chain on all golden cases (b)", {
  skip_if_not_installed("covarepr", "0.3.0")
  for (id in et_cases) {
    s <- vq_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    got <- et_quiet(trk_covarep_env_te(s$file, s$begin, s$end, verbose = FALSE))
    e <- read_golden(id, "mcep")
    expect_identical(dim(got$mcep), dim(e), info = id)
    expect_parity(got$mcep, e, rel = 0, abs = et_bound(), label = paste(id, "mcep"))
    expect_equal(attr(got, "startTime"), s$begin + read_golden(id, "srh_time")[1], tolerance = 1e-12, info = id)
    expect_identical(attr(got, "endRecord"), nrow(e), info = id)
    expect_equal(attr(got, "sampleRate"), 100)
    # TE orders of the golden: MATLAB round(0.5 * fs / f0) (half away from zero) of the SRH track, 0 -> 100 Hz
    f0 <- read_golden(id, "srh_F0s"); f0[f0 == 0] <- 100
    expect_equal(as.vector(read_golden(id, "mcep_te")), floor(0.5 * attr(got, "origFreq") / f0 + 0.5), info = id)
  }
})

test_that("trk_covarep_env_te == direct covarepr calls (a, c)", {
  skip_if_not_installed("covarepr", "0.3.0")
  for (id in c("vowel_16k", "a1_8k", "stereo_22k")) {
    s <- vq_case_source(id)
    w <- et_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
    got <- et_quiet(trk_covarep_env_te(s$file, s$begin, s$end, verbose = FALSE))
    r <- et_quiet(et_ref(w$x, w$fs))
    expect_s3_class(got, "AsspDataObj")
    expect_identical(names(got), "mcep")
    expect_identical(unname(got$mcep), unname(r$mcep), info = id)      # exact: same calls, same order
    expect_identical(attr(got, "trackFormats"), "REAL64")
    expect_equal(attr(got, "origFreq"), w$fs)
    expect_equal(attr(got, "startTime"), s$begin + r$time[1], tolerance = 1e-12)
  }
})

test_that("beginTime offsets startTime; mcep_order, windowShift and F0 range are used (c)", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- vq_case_source("vowel_16k")
  x <- et_quiet(trk_covarep_env_te(s$file, 0.25, 0.75, mcep_order = 12, windowShift = 20, minF = 60, maxF = 400,
                                   verbose = FALSE))
  w <- et_quiet(.cvp_load_wave(s$file, 0.25, 0.75, fn = "t"))
  r <- et_quiet(et_ref(w$x, w$fs, minF = 60, maxF = 400, hop = 20, order = 12))
  expect_identical(ncol(x$mcep), 13L)
  expect_identical(unname(x$mcep), unname(r$mcep))
  expect_equal(attr(x, "sampleRate"), 50)
  expect_equal(attr(x, "startTime"), 0.25 + r$time[1], tolerance = 1e-12)
})

test_that("a1.wav (44.1 kHz) gives finite coefficients", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1()
  skip_if(f == "" || !file.exists(f), "input not found")
  x <- et_quiet(trk_covarep_env_te(f, 1.5, 1.75, verbose = FALSE))
  expect_identical(ncol(x$mcep), 25L)
  expect_true(all(is.finite(x$mcep)))
  expect_equal(attr(x, "origFreq"), 44100)
})

test_that("multiple files keep their slots; toFile writes SSFF that reads back (d, f)", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- vq_case_source("vowel_16k")
  res <- et_quiet(trk_covarep_env_te(c(s$file, s$file), beginTime = c(0, 0.25), endTime = c(0.5, 0.75), verbose = FALSE))
  expect_length(res, 2L)
  expect_equal(attr(res[[2]], "startTime"), 0.25 + attr(res[[1]], "startTime"), tolerance = 1e-12)
  out <- tempfile(); dir.create(out); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  n <- et_quiet(trk_covarep_env_te(s$file, 0, 0.5, toFile = TRUE, outputDirectory = out, verbose = FALSE))
  expect_identical(as.integer(n), 1L)
  p <- file.path(out, sub("\\.wav$", ".ete", basename(s$file)))
  expect_true(file.exists(p))
  back <- read_ssff(p)
  expect_equal(as.numeric(back$mcep), as.numeric(res[[1]]$mcep), tolerance = 1e-12)
})

test_that("short or silent input: warning, NULL slot, batch continues (e)", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- vq_case_source("vowel_16k")
  mk <- function(x, env = parent.frame()) {
    f <- tempfile(fileext = ".wav"); withr::defer(unlink(f), envir = env)
    superassp:::.write_wav_file(f, pmin(pmax(x, -1), 1 - 2^-20) * 2^31, 16000, channels = 1); f
  }
  short <- mk(0.1 * stats::rnorm(300))                      # shorter than the SRH analysis
  silent <- mk(numeric(8000))
  msgs <- character()
  res <- withCallingHandlers(
    trk_covarep_env_te(c(short, s$file, silent), 0, 0.5, verbose = FALSE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_equal(sum(grepl("skipped", msgs)), 2L)
  expect_length(res, 3L)
  expect_null(res[[1]])
  expect_s3_class(res[[2]], "AsspDataObj")
  expect_null(res[[3]])                                      # silent: sin_analysis finds no usable window
})

test_that("arguments are validated up front", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- vq_case_source("vowel_16k")
  expect_error(trk_covarep_env_te(s$file, minF = 500, maxF = 50, verbose = FALSE), "minF")
  expect_error(trk_covarep_env_te(s$file, windowShift = 0, verbose = FALSE), "windowShift")
  expect_error(trk_covarep_env_te(s$file, mcep_order = 2.5, verbose = FALSE), "mcep_order")
  expect_error(trk_covarep_env_te(file.path(tempdir(), "no-such.wav"), verbose = FALSE), "do not exist")
})
