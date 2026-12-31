# trk_hmpd on covarepr (recipe a-g). Golden: MATLAB COVAREP hmpd_analysis(x, fs, [], opt) on vowel_16k only,
# with the MATLAB `rand` draws recorded (hmpd_u) and replayed. Timed under devtools::load_all() (unoptimised): the whole file
# takes about 31 s (golden-replay case 6.6 s, seeded-wrapper case 14.5 s, the rest under 6 s each), so nothing is gated.

hp_quiet <- function(expr) withCallingHandlers(expr, warning = function(w) {
  if (grepl("no tabulated filter|parity with MATLAB|channel 1\\s+only", conditionMessage(w))) {
    invokeRestart("muffleWarning")
  }
})
hp_wav <- function(x, fs, env = parent.frame()) {
  f <- tempfile(fileext = ".wav")
  withr::defer(unlink(f), envir = env)
  superassp:::.write_wav_file(f, pmin(pmax(x, -1), 1 - 2^-20) * 2^31, fs, channels = 1)
  f
}
# options trk_hmpd applies by default (the COVAREP script's, as in the golden generator)
hp_opt <- function() {
  utils::modifyList(covarepr::cvp_hmpd_options(),
                    list(usemex = FALSE, amp_enc_method = 2, amp_log = TRUE, amp_order = 39,
                         pdd_log = TRUE, pdd_order = 12, pdm_log = TRUE, pdm_order = 24))
}
hp_direct <- function(w, seed) {
  set.seed(seed)
  hp_quiet(covarepr::cvp_hmpd_analysis(w$x, w$fs, NULL, hp_opt()))
}
hp_vowel <- function() vq_case_source("vowel_16k")

test_that("trk_hmpd function attributes are set (g)", {
  expect_equal(attr(trk_hmpd, "ext"), "hpd")
  expect_equal(attr(trk_hmpd, "tracks"), c("f0", "ae", "pdm", "pdd"))
  expect_equal(attr(trk_hmpd, "outputType"), "SSFF")
  expect_equal(attr(trk_hmpd, "nativeFiletypes"), character())
})

test_that("trk_hmpd equals MATLAB COVAREP given MATLAB's random draws (b, c)", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- hp_vowel()
  expect_true(file.exists(s$file), info = "input not found for vowel_16k")
  skip_if(!file.exists(s$file), "input not found")
  u <- read_golden("vowel_16k", "hmpd_u")
  expect_gt(length(u), 30000L)
  expect_length(read_golden("vowel_16k", "hmpd_n"), 0L)    # no randn draws to replay
  pos <- 0
  replay <- function(n, min = 0, max = 1) { r <- u[pos + seq_len(n)]; pos <<- pos + n; r }
  testthat::local_mocked_bindings(runif = replay, .package = "stats")
  got <- hp_quiet(trk_hmpd(s$file, beginTime = s$begin, endTime = s$end, verbose = FALSE))
  expect_equal(pos, length(u))                         # exactly MATLAB's draws consumed
  expect_s3_class(got, "AsspDataObj")
  expect_identical(names(got), c("f0", "ae", "pdm", "pdd"))

  f0s <- read_golden("vowel_16k", "hmpd_f0s")
  e_ae <- read_golden("vowel_16k", "hmpd_AE")
  e_pdm <- read_golden("vowel_16k", "hmpd_PDM")
  e_pdd <- read_golden("vowel_16k", "hmpd_PDD")
  n <- nrow(f0s)
  expect_identical(nrow(got$ae), n)
  expect_parity(as.numeric(got$f0), f0s[, 2], label = "f0")
  expect_equal(attr(got, "startTime"), s$begin + f0s[1, 1], tolerance = 1e-12)
  expect_equal(attr(got, "sampleRate"), 1 / median(diff(f0s[, 1])), tolerance = 1e-9)
  expect_parity(got$ae, e_ae, rel = 0, abs = parity_bound_hmpd_aecep, label = "AE")
  d <- got$pdm - e_pdm
  expect_parity(d - round(d / 2 / pi) * 2 * pi, 0 * d, rel = 0, abs = parity_bound_hmpd_pdm, label = "PDM mod 2pi")
  k <- parity_feat_hmpdd_edge_rows
  inn <- (k + 1L):(n - k)                                  # first and last 9 rows not compared (QUIRKS M5.3)
  expect_parity(got$pdd[inn, ], e_pdd[inn, ], rel = 0, abs = parity_bound_hmpd_pdd_an, label = "PDD interior")
  expect_true(all(is.finite(got$pdd)))
})

test_that("seeded wrapper == direct covarepr call under the same seed; window, toFile, .Random.seed (a, c, d, f)", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- hp_vowel()
  skip_if(!file.exists(s$file), "input not found")
  set.seed(7); before <- .Random.seed
  win <- hp_quiet(trk_hmpd(s$file, beginTime = 0.2, endTime = 1, seed = 1, verbose = FALSE))
  expect_identical(.Random.seed, before)                   # caller's RNG state restored
  w <- hp_quiet(.cvp_load_wave(s$file, 0.2, 1, fn = "t"))
  d <- hp_direct(w, 1)
  expect_identical(as.numeric(win$f0), as.numeric(d$f0s[, 2]))
  for (tr in c("AE", "PDM", "PDD")) {
    expect_identical(unname(win[[tolower(tr)]]), unname(d[[tr]]), info = tr)
  }
  expect_identical(attr(win, "trackFormats"), rep("REAL64", 4L))
  expect_equal(attr(win, "startTime"), 0.2 + unname(d$f0s[1, 1]), tolerance = 1e-12)
  expect_equal(attr(win, "sampleRate"), 200, tolerance = 1e-9)    # regularstepsize 5 ms
  expect_equal(attr(win, "origFreq"), 16000)
  expect_equal(attr(win, "endRecord"), nrow(d$f0s))
  expect_equal(c(ncol(win$ae), ncol(win$pdm), ncol(win$pdd)), c(40L, 25L, 13L))

  out <- tempfile(); dir.create(out); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  n <- hp_quiet(trk_hmpd(s$file, beginTime = 0.2, endTime = 1, seed = 1, toFile = TRUE,
                         outputDirectory = out, verbose = FALSE))
  expect_identical(as.integer(n), 1L)
  p <- file.path(out, sub("\\.wav$", ".hpd", basename(s$file)))
  expect_true(file.exists(p))
  back <- read_ssff(p)
  for (tr in c("f0", "ae", "pdm", "pdd")) {
    expect_equal(unname(as.matrix(back[[tr]])), unname(as.matrix(win[[tr]])), tolerance = 1e-12, info = tr)
  }
  expect_equal(attr(back, "startTime"), attr(win, "startTime"), tolerance = 1e-9)
})

test_that("a signal too short for HMPD gives a warning and a NULL slot; the batch continues (e)", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- hp_vowel()
  skip_if(!file.exists(s$file), "input not found")
  # 0.1 s of the vowel: covarepr's smoothing filters need more frames ("filtfilt: data length must exceed 72")
  msgs <- character()
  res <- withCallingHandlers(
    trk_hmpd(c(s$file, s$file), beginTime = c(0, 0.2), endTime = c(0.1, 1), seed = 1, verbose = FALSE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_equal(sum(grepl("skipped", msgs)), 1L)
  expect_true(any(grepl("data length must exceed", msgs)))   # covarepr's reason, interpolated
  expect_length(res, 2L)
  expect_null(res[[1]])
  expect_s3_class(res[[2]], "AsspDataObj")
  out <- tempfile(); dir.create(out); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  expect_warning(
    n <- trk_hmpd(s$file, endTime = 0.1, seed = 1, toFile = TRUE, outputDirectory = out, verbose = FALSE),
    "skipped")
  expect_identical(as.integer(n), 0L)
  expect_length(list.files(out), 0L)
})

test_that("arguments are validated before any file is processed", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- hp_vowel()
  skip_if(!file.exists(s$file), "input not found")
  expect_error(trk_hmpd(s$file, seed = "a", verbose = FALSE), "seed")
  expect_error(trk_hmpd(s$file, seed = c(1, 2), verbose = FALSE), "seed")
  expect_error(trk_hmpd(s$file, f0s = 1:3, verbose = FALSE), "f0s")
  expect_error(trk_hmpd(s$file, f0min = 500, f0max = 100, verbose = FALSE), "f0min")
  expect_error(trk_hmpd(s$file, options = list(no_such_option = 1), verbose = FALSE), "no_such_option")
  expect_error(trk_hmpd(character(0), verbose = FALSE), "No input files")
  expect_error(trk_hmpd(file.path(tempdir(), "no-such.wav"), verbose = FALSE), "do not exist")
})

test_that("stereo input uses channel 1 with a warning", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- vq_case_source("stereo_22k")
  skip_if(!file.exists(s$file), "input not found")
  # stereo_22k is not a golden HMPD case; the loader warning is what is observed
  f <- tempfile(fileext = ".wav"); file.copy(s$file, f); on.exit(unlink(f), add = TRUE)
  msgs <- character()
  withCallingHandlers(
    trk_hmpd(f, beginTime = s$begin, endTime = s$end, verbose = FALSE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("2 channels", msgs)))
})

test_that(".cvp_with_seed seeds, restores the caller's RNG state and leaves NULL alone", {
  f <- function(seed) superassp:::.cvp_with_seed(seed, stats::runif(3))
  expect_identical(f(5), f(5))
  set.seed(11); before <- .Random.seed
  f(5)
  expect_identical(.Random.seed, before)
  # no .Random.seed in the session: removed again afterwards
  rm(".Random.seed", envir = globalenv())
  f(5)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  # NULL: unseeded, state advances
  set.seed(11); before <- .Random.seed
  f(NULL)
  expect_false(identical(.Random.seed, before))
})
