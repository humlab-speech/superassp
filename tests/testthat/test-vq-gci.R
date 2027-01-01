# trk_covarep_vq_gci(): GCI-anchored voice quality tracks via covarepr (recipe a-g, Task 7)

vqg_frames <- function(fs, n) (0:(ceiling(n / round(0.01 * fs)) - 1)) * 10 / 1000
vqg_expected <- function(gci, vq, fs, n) {
  lapply(vq, function(v) .vqg_interpolate_gci_values(gci / fs, if (is.matrix(v)) v[, 2] else v, vqg_frames(fs, n), fs))
}
vqg_track <- function(obj, nm) as.numeric(obj[[nm]])

test_that("trk_covarep_vq_gci == direct covarepr call on the loader output (a)", {
  skip_if_not_installed("covarepr", "0.3.0")
  ids <- vq_cases()
  expect_gte(length(ids), 7L)
  for (id in ids) {
    s <- vq_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    w <- vq_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
    d <- vq_direct(w)
    e <- vqg_expected(d$p$gci, d$vq, w$fs, length(w$x))
    got <- vq_quiet(trk_covarep_vq_gci(s$file, beginTime = s$begin, endTime = s$end, verbose = FALSE))
    for (nm in c("naq", "qoq", "h1h2", "hrf", "psp")) {
      expect_identical(vqg_track(got, nm), e[[toupper(nm)]], info = paste(id, nm))
    }
  }
})

test_that("trk_covarep_vq_gci matches the MATLAB COVAREP pipeline (b)", {
  skip_if_not_installed("covarepr", "0.3.0")
  ids <- vq_cases()
  expect_gte(length(ids), 7L)
  pending <- NULL
  for (id in ids) {
    inp <- vq_golden_input(id)
    expect_false(is.null(inp), info = paste("input not found for", id))
    if (is.null(inp)) next
    got <- vq_quiet(trk_covarep_vq_gci(inp$file, beginTime = inp$begin, endTime = inp$end, verbose = FALSE))
    fs <- vq_case_source(id)$fs
    n <- length(read_golden(id, "iaif_gci_g"))
    gold <- vq_golden(id)
    gci <- read_golden(id, "gci")
    expect_identical(length(gci), nrow(gold$NAQ), info = id)
    e <- vqg_expected(gci, gold, fs, n)
    for (nm in c("naq", "qoq", "h1h2", "hrf", "psp")) {
      a <- vqg_track(got, nm); x <- e[[toupper(nm)]]
      if (nm == "hrf") {
        # flat-spectrum frames (24 in MATLAB) may be 0 on Windows: not interpolated away
        expect_false(any(gold$HRF[, 2] == 24), info = paste(id, "no flat-spectrum frame expected in goldens"))
      }
      pending <- c(pending, vq_parity(a, x, toupper(nm), id))
    }
  }
  vq_skip_pending(pending)
})

test_that("instant-level values match MATLAB get_vq_params; times one sample later (b, c)", {
  skip_if_not_installed("covarepr", "0.3.0")
  pending <- NULL
  expect_gte(length(vq_cases()), 7L)
  for (id in vq_cases()) {
    inp <- vq_golden_input(id)
    if (is.null(inp)) next
    w <- vq_quiet(.cvp_load_wave(inp$file, inp$begin, inp$end, fn = "t"))
    a <- vq_quiet(.cvp_vq_analyse(w, fn = "t", file = inp$file))
    expect_identical(as.numeric(a$gci), read_golden(id, "gci"), info = id)
    gold <- vq_golden(id)
    pending <- c(pending, vq_expect_vq(lapply(a$vq, function(m) m[, 2]), lapply(gold, function(m) m[, 2]), id))
    # MATLAB's own time stamps (1-based sample number / fs) are the same one-sample-later times
    expect_equal(a$vq$NAQ[, 1], gold$NAQ[, 1], tolerance = 1e-12, info = id)
    # covarepr stamps each value one sample after its instant gci / fs (QUIRKS / COVAREP convention)
    for (nm in names(a$vq)) {
      expect_equal(a$vq[[nm]][, 1], (a$gci + 1) / w$fs, tolerance = 1e-12, info = paste(id, nm))
    }
  }
  vq_skip_pending(pending)
})

test_that("frame grid: 100 Hz, startTime = beginTime, origFreq = audio rate (c)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  got <- vq_quiet(trk_covarep_vq_gci(f, beginTime = 1.2, endTime = 1.9, verbose = FALSE))
  w <- .cvp_load_wave(f, 1.2, 1.9, fn = "t")
  expect_equal(sample_rate(got), 100)
  expect_equal(start_time(got), 1.2, tolerance = 1e-12)
  expect_equal(attr(got, "origFreq"), w$fs)
  expect_equal(n_records(got), ceiling(length(w$x) / round(0.01 * w$fs)))
  expect_equal(dim(got$naq), c(n_records(got), 1L))
  expect_equal(unname(track_formats(got)), rep("REAL32", 5L))
})

test_that("beginTime/endTime window the signal sample-accurately (d)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  w <- .cvp_load_wave(f, 1.2, 1.9, fn = "t")
  d <- vq_direct(w)
  e <- vqg_expected(d$p$gci, d$vq, w$fs, length(w$x))
  got <- vq_quiet(trk_covarep_vq_gci(f, beginTime = 1.2, endTime = 1.9, verbose = FALSE))
  expect_identical(vqg_track(got, "naq"), e$NAQ)
  expect_identical(vqg_track(got, "psp"), e$PSP)
  two <- vq_quiet(trk_covarep_vq_gci(c(f, f), beginTime = c(1.2, 0.5), endTime = c(1.9, 1.5), verbose = FALSE))
  expect_length(two, 2L)
  expect_equal(start_time(two[[2]]), 0.5)
  expect_lt(n_records(two[[1]]), n_records(two[[2]]))
})

test_that("no voiced frames: warning + NULL, batch continues (e, ledger 1, 3)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  # a1.wav has no voiced frame in its first 0.5 s
  expect_warning(
    r0 <- trk_covarep_vq_gci(f, beginTime = 0, endTime = 0.5, verbose = FALSE),
    "no voiced frames|skipped"
  )
  expect_null(r0)
  r <- suppressWarnings(trk_covarep_vq_gci(c(f, f), beginTime = c(0, 1.2), endTime = c(0.5, 1.9), verbose = FALSE))
  expect_length(r, 2L)
  expect_null(r[[1]])
  expect_s3_class(r[[2]], "AsspDataObj")
  # fewer than 2 supplied instants inside the window
  expect_warning(
    r1 <- trk_covarep_vq_gci(f, gci_times = c(5, 6), beginTime = 0, endTime = 0.5, verbose = FALSE),
    "skipped"
  )
  expect_null(r1)
  # silent audio
  sil <- tempfile(fileext = ".wav"); on.exit(unlink(sil), add = TRUE)
  vq_write_wav32(sil, rep(0, 16000), 16000)
  expect_warning(r2 <- trk_covarep_vq_gci(sil, verbose = FALSE), "skipped")
  expect_null(r2)
})

test_that("toFile round trip via read_ssff (f)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  dir <- withr::local_tempdir()
  obj <- vq_quiet(trk_covarep_vq_gci(f, beginTime = 1.2, endTime = 1.9, verbose = FALSE))
  paths <- vq_quiet(trk_covarep_vq_gci(f, beginTime = 1.2, endTime = 1.9, toFile = TRUE,
                                       outputDirectory = dir, verbose = FALSE))
  # D15: a count like every other trk_* wrapper, not the paths.
  expect_identical(paths, 1L)
  out_file <- file.path(dir, sub("\\.wav$", ".vqg", basename(f)))
  expect_true(file.exists(out_file))
  back <- read_ssff(out_file)
  expect_equal(track_names(back), c("naq", "qoq", "h1h2", "hrf", "psp"))
  expect_equal(n_records(back), n_records(obj))
  expect_equal(sample_rate(back), 100)
  expect_equal(as.numeric(back$naq), as.numeric(obj$naq), tolerance = 1e-6)
  expect_equal(as.numeric(back$psp), as.numeric(obj$psp), tolerance = 1e-6)
})

test_that("trk_covarep_vq_gci function attributes are set (g)", {
  expect_equal(attr(trk_covarep_vq_gci, "ext"), "vqg")
  expect_equal(attr(trk_covarep_vq_gci, "tracks"), c("naq", "qoq", "h1h2", "hrf", "psp"))
  expect_equal(attr(trk_covarep_vq_gci, "outputType"), "SSFF")
  expect_true(is.character(attr(trk_covarep_vq_gci, "nativeFiletypes")))
})

test_that("supplied gci_times: used as given, validated, sorted (ledger 6)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  w <- .cvp_load_wave(f, 1.2, 1.9, fn = "t")
  p <- vq_quiet(.cvp_gci_pipeline(w$x, w$fs, fn = "t", file = f))
  gt <- p$gci / w$fs  # COVAREP convention: first sample at 1/fs
  auto <- vq_quiet(trk_covarep_vq_gci(f, beginTime = 1.2, endTime = 1.9, verbose = FALSE))
  given <- vq_quiet(trk_covarep_vq_gci(f, gci_times = gt, beginTime = 1.2, endTime = 1.9, verbose = FALSE))
  shuffled <- vq_quiet(trk_covarep_vq_gci(f, gci_times = rev(c(gt, gt[3])), beginTime = 1.2, endTime = 1.9, verbose = FALSE))
  expect_identical(vqg_track(given, "naq"), vqg_track(auto, "naq"))
  expect_identical(vqg_track(shuffled, "hrf"), vqg_track(auto, "hrf"))
  lst <- vq_quiet(trk_covarep_vq_gci(c(f, f), gci_times = list(gt, NULL), beginTime = 1.2, endTime = 1.9, verbose = FALSE))
  expect_identical(vqg_track(lst[[1]], "psp"), vqg_track(lst[[2]], "psp"))
  expect_error(trk_covarep_vq_gci(f, gci_times = c(0.1, NA), verbose = FALSE), "finite and positive")
  expect_error(trk_covarep_vq_gci(f, gci_times = c(0.1, -0.2), verbose = FALSE), "finite and positive")
  expect_error(trk_covarep_vq_gci(f, gci_times = 0.1, verbose = FALSE), "at least 2")
  expect_error(trk_covarep_vq_gci(f, gci_times = "a", verbose = FALSE), "numeric")
  expect_error(trk_covarep_vq_gci(c(f, f), gci_times = list(gt), verbose = FALSE),
               "one entry per file")
  expect_error(trk_covarep_vq_gci("nonexistent.wav", verbose = FALSE), "do not exist")
})

test_that("period outside 20-500 Hz gives 0, not NA; HRF flat frames 0 or 24 (QUIRKS)", {
  skip_if_not_installed("covarepr", "0.3.0")
  fs <- 16000
  n <- 3 * fs
  pulse <- numeric(n); pulse[seq(100, n, by = 133)] <- 1  # impulse train, flat spectrum frames
  gf <- as.numeric(stats::filter(pulse, 0.99, method = "recursive"))
  gfd <- c(0, diff(gf))
  g_ok <- seq(1000, 40000, by = 133) / fs
  r <- covarepr::cvp_get_vq_params(gf, gfd, fs, g_ok)
  expect_false(anyNA(unlist(r)))
  # impulse-train flow: HRF is 40.0795 on all but a few frames (measured: 291 of 294 identical); a flat-spectrum
  # frame would be 24 (macOS/Linux) or 0 (Windows), never anything else
  h <- r$HRF[, 2]
  expect_true(all(abs(h - 40.079478) < 1e-3 | h %in% c(0, 24)))
  expect_gt(sum(abs(h - 40.079478) < 1e-3), 0.9 * length(h))
  # periods of 0.1 s (10 Hz) and 1 ms (1 kHz): value 0, time still present
  slow <- covarepr::cvp_get_vq_params(gf, gfd, fs, c(0.1, 0.2, 0.3, 0.4))
  fast <- covarepr::cvp_get_vq_params(gf, gfd, fs, c(0.1, 0.101, 0.102, 0.103))
  for (nm in c("NAQ", "QOQ", "H1H2", "HRF", "PSP")) {
    expect_false(anyNA(slow[[nm]]), info = nm)
    expect_true(all(slow[[nm]][, 2] == 0), info = nm)
    expect_true(all(fast[[nm]][, 2] == 0), info = nm)
  }
  # through the wrapper: user GCIs 0.1 s apart -> an all-zero track (no valid instant), not NA
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  got <- vq_quiet(trk_covarep_vq_gci(f, gci_times = c(0.5, 0.6, 0.7, 0.8), beginTime = 0, endTime = 1, verbose = FALSE))
  expect_false(anyNA(got$naq))
  expect_true(all(got$naq == 0))
})

test_that("non-whole sample rate aborts with a hint, per file warning + skip", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  testthat::local_mocked_bindings(
    .cvp_load_wave = function(...) list(x = sin(2 * pi * 100 * (1:8000) / 16000.5), fs = 16000.5)
  )
  expect_warning(r <- trk_covarep_vq_gci(f, verbose = FALSE), "whole number")
  expect_null(r)
})

test_that("trk_covarep_vq_gci handles multiple files and is deterministic", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  r <- vq_quiet(trk_covarep_vq_gci(c(f, f), beginTime = 1.2, endTime = 1.9, verbose = FALSE))
  expect_length(r, 2L)
  expect_identical(as.numeric(r[[1]]$naq), as.numeric(r[[2]]$naq))
})
