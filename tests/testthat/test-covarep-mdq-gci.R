# trk_covarep_mdq / trk_covarep_gci_se_vq: SE-VQ GCIs and MDQ through covarepr, composed as MATLAB Voice
# Analysis Toolkit does (planning/2026-12-30-vat-equivalence.md). Goldens: MATLAB COVAREP R2025b,
# generate.m step 10 (sevq_mdq: GCI time (s, zero-based) and MDQ per GCI; sevq_creak_gci on creak_8k).

sq_quiet <- function(expr) withCallingHandlers(expr, warning = function(w) {
  if (grepl("channel 1\\s+only|no tabulated filter design", conditionMessage(w))) invokeRestart("muffleWarning")
})
sq_cases <- c("a1_8k", "a1_win_44k_16", "creak_8k", "stereo_22k", "vowel_12k", "vowel_16k")
# Independent restatement of the chain with direct covarepr calls (no wrapper code)
sq_ref <- function(x, fs) {
  srh <- covarepr::cvp_pitch_srh(x, fs, 50, 500, 10)
  v <- srh$F0s > 50 & srh$F0s < 500 & srh$VUVDecisions == 1
  f0m <- stats::median(srh$F0s[v])
  g <- round(as.numeric(covarepr::cvp_se_vq(x, fs, f0m)) * fs) + 1
  res <- covarepr::cvp_lpcresidual(x, round(0.025 * fs), round(0.005 * fs), round(fs / 1000) + 2)$res
  list(f0m = f0m, gci = g, mdq = covarepr::cvp_mdq(res, fs, (g - 1) / fs))
}
sq_a1 <- function() readRDS(test_path("golden", "voiceanalysis", "a1.rds"))
# a1.rds (MATLAB VAT recording, 16 kHz) as a 32-bit wav, scaled to full scale (the exports peak-normalise too)
sq_a1_wav <- function(env = parent.frame()) {
  a <- sq_a1(); f <- tempfile(fileext = ".wav")
  vq_write_wav32(f, a$x / max(abs(a$x)), a$fs)
  withr::defer(unlink(f), envir = env)
  f
}
sq_wav <- function(x, fs = 16000, env = parent.frame()) {
  f <- tempfile(fileext = ".wav"); vq_write_wav32(f, x, fs)
  withr::defer(unlink(f), envir = env)
  f
}

test_that("function attributes are set", {
  for (f in list(trk_covarep_mdq, trk_covarep_gci_se_vq)) {
    expect_equal(attr(f, "outputType"), "SSFF")
    expect_equal(attr(f, "nativeFiletypes"), character())
  }
  expect_equal(attr(trk_covarep_mdq, "ext"), "mdq")
  expect_equal(attr(trk_covarep_mdq, "tracks"), "mdq")
  expect_equal(attr(trk_covarep_gci_se_vq, "ext"), "gcv")
  expect_equal(attr(trk_covarep_gci_se_vq, "tracks"), "gci")
})

test_that("arguments are validated up front", {
  skip_if_not_installed("covarepr")
  f <- vq_a1()
  skip_if(f == "")
  for (fn in list(trk_covarep_mdq, trk_covarep_gci_se_vq)) {
    expect_error(fn(f, minF = 600, maxF = 500, verbose = FALSE), "minF")
    expect_error(fn(f, minF = -1, verbose = FALSE), "minF")
    expect_error(fn(f, f0mean = c(100, 120), verbose = FALSE), "f0mean")
    expect_error(fn(f, f0mean = 0, verbose = FALSE), "f0mean")
    expect_error(fn(character(), verbose = FALSE), "No input files")
    expect_error(fn(file.path(tempdir(), "does-not-exist.wav"), verbose = FALSE), "do not exist")
  }
  expect_error(trk_covarep_gci_se_vq(f, use_creak = NA, verbose = FALSE), "use_creak")
})

# MEASURED (max over the six cases, MATLAB R2025b): GCI times and sample indices identical (0) and MDQ difference 0
# on every case except a1_win_44k_16, where 3 of 29 GCIs (21, 27, 28) have a different MDQ:
# |diff| 5.3e-4, 1.63e-2, 5.4e-4. Identical on covarepr 0.3.0 (fftw-3.3.8) and 0.2.1 (pocketfft), so no backend gate.
# KNOWN, NOT FIXED HERE (covarepr, upstream): the deviation is in cvp_lpcresidual, not cvp_mdq. Isolated with
# MATLAB R2025b on this case's window (scratch run, not committed): MATLAB mdq() on covarepr's residual equals
# cvp_mdq exactly (0 difference, same GCIs); MATLAB mdq() on MATLAB's own lpcresidual() reproduces the three golden
# deviations. MATLAB lpcresidual vs cvp_lpcresidual (order 46, 1103-sample Hann frames at 44.1 kHz): residual max
# |diff| 0.197 of peak (median 1.2e-4); LPC coefficients differ in 46 of 50 frames (median 7.7e-3, max 2.7). The
# frame autocorrelation matrix is ill-conditioned (cond ~4e8), which amplifies rounding differences between
# Levinson implementations; at 16 kHz a1.rds the residual is exact. The pins below describe this deviation only.
test_that("GCIs and per-GCI MDQ equal the MATLAB COVAREP golden (b)", {
  skip_if_not_installed("covarepr")
  for (id in sq_cases) {
    s <- vq_case_source(id)
    expect_true(file.exists(s$file), info = id)
    w <- sq_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
    e <- read_golden(id, "sevq_mdq")
    expect_equal(read_golden(id, "polarity") %in% c(-1, 1), TRUE)       # fixture sanity: the run was complete
    gci <- sq_quiet(trk_covarep_gci_se_vq(s$file, s$begin, s$end, verbose = FALSE))
    # GCI: exactly MATLAB's (times are (sample - 1) / fs, so the 1-based sample is round(t * fs) + 1)
    expect_identical(attr(gci, "gci_sample"), as.integer(round(e[, 1] * w$fs) + 1), info = id)
    expect_identical(which(gci$gci[, 1] == 1L), attr(gci, "gci_sample"), info = id)
    # per-GCI MDQ from the same composition as the wrapper
    r <- sq_quiet(sq_ref(w$x, w$fs))
    expect_parity(r$mdq[, "time"], e[, 1], rel = 0, abs = 1e-12, label = paste(id, "gci time"))
    if (id == "a1_win_44k_16") {
      d <- abs(r$mdq[, "mdq"] - e[, 2])
      expect_identical(which(d > 1e-12), c(21L, 27L, 28L))
      expect_lt(max(d), 0.0165)                                          # measured 1.635e-2
    } else {
      expect_parity(r$mdq[, "mdq"], e[, 2], rel = 0, abs = 1e-12, label = paste(id, "mdq"))
    }
    # the wrapper's 100 Hz track is approx() of the golden per-GCI values on the 10 ms grid
    m <- sq_quiet(trk_covarep_mdq(s$file, s$begin, s$end, verbose = FALSE))
    nfr <- max(1L, floor(length(w$x) / round(0.01 * w$fs)))
    ref <- stats::approx(e[, 1], e[, 2], xout = seq(0, by = 0.01, length.out = nfr), rule = 2)$y
    expect_equal(length(m$mdq), nfr, info = id)
    expect_parity(m$mdq[, 1], ref, rel = 0, abs = if (id == "a1_win_44k_16") 0.0165 else 1e-12, label = paste(id, "mdq track"))
  }
})

test_that("F0mean equals the MATLAB value stored with the golden", {
  skip_if_not_installed("covarepr")
  for (id in sq_cases) {
    mf <- jsonlite::read_json(file.path(test_path("golden", "covarep", id), "manifest.json"))
    s <- vq_case_source(id)
    g <- sq_quiet(trk_covarep_gci_se_vq(s$file, s$begin, s$end, verbose = FALSE))
    expect_equal(attr(g, "F0mean"), mf$params$sevq_F0mean, tolerance = 1e-12, info = id)
    expect_identical(attr(g, "n_gci"), as.integer(mf$params$sevq_n_gci), info = id)
  }
})

test_that("use_creak reproduces MATLAB's se_vq with the held creak decisions (creak_8k) (b)", {
  skip_if_not_installed("covarepr")
  s <- vq_case_source("creak_8k")
  e <- read_golden("creak_8k", "sevq_creak_gci")
  g <- sq_quiet(trk_covarep_gci_se_vq(s$file, s$begin, s$end, use_creak = TRUE, verbose = FALSE))
  g0 <- sq_quiet(trk_covarep_gci_se_vq(s$file, s$begin, s$end, verbose = FALSE))
  expect_identical(attr(g, "gci_sample"), as.integer(round(e * 8000) + 1))
  expect_lt(attr(g, "n_gci"), attr(g0, "n_gci"))                         # the post-processing removes GCIs here (41 -> 35)
  # per-sample decisions: independent restatement from creak_bin (value, frame-end sample)
  w <- sq_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
  b <- covarepr::cvp_detect_creaky_voice(w$x, w$fs)$creak_bin
  n <- length(w$x); ends <- c(0L, pmin(as.integer(round(b[, 2])), n))
  cr <- rep(as.integer(b[nrow(b), 1]), n)                                # the last decision holds over the remainder
  for (k in seq_len(nrow(b))) if (ends[k + 1L] > ends[k]) cr[(ends[k] + 1L):ends[k + 1L]] <- as.integer(b[k, 1])
  expect_identical(.cvp_creak_per_sample(w$x, w$fs, fn = "t"), cr)
  expect_identical(sum(cr == 1L), as.integer(jsonlite::read_json(
    file.path(test_path("golden", "covarep", "creak_8k"), "manifest.json"))$params$sevq_creak_n_on))
})

test_that("wrappers == direct covarepr calls composed in the test (a, c)", {
  skip_if_not_installed("covarepr")
  for (id in c("vowel_16k", "a1_8k", "stereo_22k")) {
    s <- vq_case_source(id)
    w <- sq_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
    r <- sq_quiet(sq_ref(w$x, w$fs))
    g <- sq_quiet(trk_covarep_gci_se_vq(s$file, s$begin, s$end, verbose = FALSE))
    expect_s3_class(g, "AsspDataObj")
    expect_identical(names(g), "gci")
    expect_identical(attr(g, "gci_sample"), as.integer(sort(unique(r$gci))), info = id)    # exact
    expect_identical(attr(g, "F0mean"), r$f0m)
    expect_identical(attr(g, "trackFormats"), "INT16")
    expect_equal(attr(g, "sampleRate"), w$fs)
    expect_identical(dim(g$gci), c(length(w$x), 1L))
    m <- sq_quiet(trk_covarep_mdq(s$file, s$begin, s$end, verbose = FALSE))
    nfr <- max(1L, floor(length(w$x) / round(0.01 * w$fs)))
    mq <- stats::approx(r$mdq[, "time"], r$mdq[, "mdq"], xout = seq(0, by = 0.01, length.out = nfr), rule = 2)$y
    expect_identical(unname(m$mdq[, 1]), mq, info = id)                                    # exact
    expect_identical(names(m), "mdq")
    expect_identical(attr(m, "trackFormats"), "REAL32")
    expect_equal(attr(m, "sampleRate"), 100)
    expect_equal(attr(m, "origFreq"), w$fs)
    expect_equal(attr(m, "startTime"), 0)
    expect_identical(attr(m, "n_gci"), length(r$gci))
  }
})

test_that("f0mean override and F0 range are used; beginTime offsets startTime (c)", {
  skip_if_not_installed("covarepr")
  s <- vq_case_source("vowel_16k")
  w <- sq_quiet(.cvp_load_wave(s$file, 0, 0, fn = "t"))
  g <- sq_quiet(trk_covarep_gci_se_vq(s$file, f0mean = 120, verbose = FALSE))
  d <- covarepr::cvp_se_vq(w$x, w$fs, 120)
  expect_identical(attr(g, "gci_sample"), as.integer(sort(unique(round(as.numeric(d) * w$fs) + 1))))
  expect_identical(attr(g, "F0mean"), 120)
  g2 <- sq_quiet(trk_covarep_gci_se_vq(s$file, f0mean = 240, verbose = FALSE))
  expect_false(identical(attr(g2, "gci_sample"), attr(g, "gci_sample")))
  # minF / maxF set the SRH range of the F0 mean
  g3 <- sq_quiet(trk_covarep_gci_se_vq(s$file, minF = 70, maxF = 300, verbose = FALSE))
  srh <- sq_quiet(covarepr::cvp_pitch_srh(w$x, w$fs, 70, 300, 10))
  v <- srh$F0s > 70 & srh$F0s < 300 & srh$VUVDecisions == 1
  expect_identical(attr(g3, "F0mean"), stats::median(srh$F0s[v]))
  m <- sq_quiet(trk_covarep_mdq(s$file, beginTime = 0.1, endTime = 0.7, verbose = FALSE))
  expect_equal(attr(m, "startTime"), 0.1)
  expect_identical(length(m$mdq), 60L)
})

test_that("trk_covarep_mdq/gci_se_vq vs the VAT ports on the MATLAB-VAT recording a1 (c)", {
  skip_if_not_installed("covarepr")
  a <- sq_a1()
  f <- sq_a1_wav()
  # covarepr is exact against MATLAB VAT here (B1 study): same 430 GCIs, same per-GCI MDQ
  s <- sq_quiet(.cvp_sevq_gci(a$x, a$fs, 50, 500, NULL, NULL, fn = "t"))
  expect_equal(s$f0mean, 121)
  expect_identical(s$gci, as.integer(a$GCI))
  res <- covarepr::cvp_lpcresidual(a$x, 400, 80, 18)$res
  # MEASURED max |res - MATLAB VAT| (residual peak 1): 0 on covarepr 0.3.0 (fftw), 1.55e-10 on 0.2.1 (pocketfft)
  expect_parity(res, a$res, rel = 0, abs = if (.cvp_exact_platform()) 1e-14 else 3e-10, label = "LP residual vs MATLAB VAT")
  md <- covarepr::cvp_mdq(res, a$fs, (s$gci - 1) / a$fs)
  expect_parity(md[, "mdq"], a$mdq, rel = 0, abs = 1e-12, label = "mdq vs MATLAB VAT")
  g <- sq_quiet(trk_covarep_gci_se_vq(f, verbose = FALSE))
  expect_identical(attr(g, "gci_sample"), as.integer(a$GCI))             # also through the wrapper and a 32-bit wav
  m <- sq_quiet(trk_covarep_mdq(f, verbose = FALSE))
  ap <- stats::approx((a$GCI - 1) / a$fs, a$mdq, xout = seq(0, by = 0.01, length.out = length(m$mdq)), rule = 2)$y
  expect_parity(m$mdq[, 1], ap, rel = 0, abs = 1e-12, label = "mdq track vs approx(MATLAB VAT)")
  # the VAT ports (to be removed): same 403-frame grid, different GCIs (port 467, MATLAB 430)
  mv <- sq_quiet(trk_mdq_vat(f, verbose = FALSE))
  gv <- sq_quiet(trk_gci_vat(f, verbose = FALSE))
  expect_identical(length(m$mdq), length(mv$mdq)); expect_identical(length(m$mdq), 403L)
  expect_equal(attr(m, "sampleRate"), attr(mv, "sampleRate"))
  expect_equal(attr(m, "startTime"), attr(mv, "startTime"))
  expect_identical(attr(gv, "n_gci"), 467L)
  cg <- attr(g, "gci_sample"); vg <- as.integer(gv$gci_sample[, 1])
  hit <- function(ref, test) mean(vapply(ref, function(r) any(abs(test - r) <= 8), NA))   # 0.5 ms at 16 kHz
  # MEASURED: MATLAB/covarepr GCIs found by the port within 0.5 ms 0.8907; port GCIs found by covarepr 0.8201
  expect_gt(hit(cg, vg), 0.88)
  expect_gt(hit(vg, cg), 0.80)
  # MEASURED mdq track, covarepr vs port: cor 0.506, median |diff| 0.0030, max |diff| 0.137
  d <- abs(m$mdq[, 1] - mv$mdq[, 1])
  expect_gt(stats::cor(m$mdq[, 1], mv$mdq[, 1]), 0.45)
  expect_lt(stats::median(d), 0.0035)
  expect_lt(max(d), 0.15)
})

test_that("edge cases: silent, short, mostly unvoiced input (c)", {
  skip_if_not_installed("covarepr")
  a <- sq_a1()
  x <- a$x / max(abs(a$x))
  sil <- sq_wav(rep(0, 16000))
  short <- sq_wav(x[20001:20800])                                       # 50 ms
  set.seed(1); nz <- sq_wav(0.1 * stats::rnorm(16000))
  mixed <- sq_wav(c(0.1 * stats::rnorm(24000), x[20001:30000]))        # 1.5 s noise, then 0.6 s vowel
  for (fn in list(trk_covarep_mdq, trk_covarep_gci_se_vq)) {
    expect_warning(r <- fn(sil, verbose = FALSE), "digitally silent"); expect_null(r)
    expect_warning(r <- fn(short, verbose = FALSE), "skipped"); expect_null(r)
    expect_warning(r <- fn(nz, verbose = FALSE), "no voiced frames"); expect_null(r)
    r <- sq_quiet(fn(nz, f0mean = 120, verbose = FALSE))                # F0 given: SE-VQ runs, no voicing filter
    expect_s3_class(r, "AsspDataObj")
    expect_gt(attr(r, "n_gci"), 50)
    r <- sq_quiet(fn(mixed, verbose = FALSE))                           # voiced part supplies F0mean
    expect_s3_class(r, "AsspDataObj")
    expect_gt(attr(r, "F0mean"), 50)
    # a failing file leaves a NULL slot, the next file is analysed; toFile counts successes
    res <- suppressWarnings(fn(c(sil, mixed), verbose = FALSE))
    expect_length(res, 2L); expect_null(res[[1]]); expect_s3_class(res[[2]], "AsspDataObj")
    od <- withr::local_tempdir()
    expect_warning(n <- fn(c(sil, mixed), toFile = TRUE, outputDirectory = od, verbose = FALSE), "digitally silent")
    expect_identical(n, 1L)
    expect_length(list.files(od), 1L)
  }
  # the written SSFF reads back
  od <- withr::local_tempdir()
  invisible(sq_quiet(trk_covarep_mdq(mixed, toFile = TRUE, outputDirectory = od, verbose = FALSE)))
  back <- read_ssff(list.files(od, full.names = TRUE))
  expect_identical(track_names(back), "mdq")
  expect_equal(unname(back$mdq[, 1]), unname(sq_quiet(trk_covarep_mdq(mixed, verbose = FALSE))$mdq[, 1]), tolerance = 1e-6)
})
