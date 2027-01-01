# lst_covarep_vq(): per-utterance voice quality via covarepr (recipe a-g; (c) frame time is N/A for lst_, Task 7)

vql_expected <- function(vq, g, gd) {
  list(glottal_flow_max = max(g), glottal_flow_min = min(g), glottal_derivative_peak = max(abs(gd)),
       NAQ = vq_med(vq$NAQ), QOQ = vq_med(vq$QOQ), H1_H2 = vq_med(vq$H1H2), HRF = vq_med(vq$HRF), PSP = vq_med(vq$PSP))
}

test_that("lst_covarep_vq == direct covarepr call on the loader output (a)", {
  skip_if_not_installed("covarepr", "0.3.0")
  ids <- vq_cases()
  expect_gte(length(ids), 7L)
  for (id in ids) {
    s <- vq_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    w <- vq_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
    d <- vq_direct(w)
    e <- vql_expected(lapply(d$vq, function(m) m[, 2]), d$r$g, d$r$gd)
    got <- vq_quiet(lst_covarep_vq(s$file, beginTime = s$begin, endTime = s$end, verbose = FALSE))
    expect_identical(got, e, info = id)
  }
})

test_that("lst_covarep_vq matches the MATLAB COVAREP pipeline (b)", {
  skip_if_not_installed("covarepr", "0.3.0")
  ids <- vq_cases()
  expect_gte(length(ids), 7L)
  pending <- NULL
  for (id in ids) {
    inp <- vq_golden_input(id)
    expect_false(is.null(inp), info = paste("input not found for", id))
    if (is.null(inp)) next
    got <- vq_quiet(lst_covarep_vq(inp$file, beginTime = inp$begin, endTime = inp$end, verbose = FALSE))
    gold <- vq_golden(id)
    # no flat-spectrum HRF frame in these goldens (those may be 0 or 24, see test-vq-gci.R)
    expect_false(any(gold$HRF[, 2] == 24), info = id)
    e <- vql_expected(lapply(gold, function(m) m[, 2]), read_golden(id, "iaif_gci_g"), read_golden(id, "iaif_gci_gd"))
    expect_identical(names(got), names(e))
    # glottal flow summaries follow the IAIF output (parity bounds of iaif_gci)
    expect_bound(got$glottal_flow_max, e$glottal_flow_max, "gci_g", case = id)
    expect_bound(got$glottal_flow_min, e$glottal_flow_min, "gci_g", case = id)
    expect_bound(got$glottal_derivative_peak, e$glottal_derivative_peak, "gci_gd", case = id)
    for (nm in c("NAQ", "QOQ", "H1_H2", "HRF", "PSP")) {
      pending <- c(pending, vq_parity(got[[nm]], e[[nm]], if (nm == "H1_H2") "H1H2" else nm, id))
    }
  }
  vq_skip_pending(pending)
})

test_that("lst_covarep_vq works with a single file and returns the 8 documented values (structure)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  result <- vq_quiet(lst_covarep_vq(f, beginTime = 1.2, endTime = 1.9, verbose = FALSE))
  expected_params <- c("glottal_flow_max", "glottal_flow_min", "glottal_derivative_peak",
                       "NAQ", "QOQ", "H1_H2", "HRF", "PSP")
  expect_identical(names(result), expected_params)
  for (param in names(result)) expect_type(result[[param]], "double")
  # GCIs are detected automatically: every measure is available
  expect_false(anyNA(unlist(result)))
})

test_that("f0 sets the mean F0 for GCI detection; scalar, voiced-median vector and NULL (args)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  w <- vq_quiet(.cvp_load_wave(f, 1.2, 1.9, fn = "t"))
  direct <- function(f0mean) {
    p <- vq_quiet(.cvp_gci_pipeline(w$x, w$fs, f0mean = f0mean, fn = "t", file = f))
    r <- covarepr::cvp_iaif_gci(p$polarity * w$x, w$fs, p$gci / w$fs)
    vql_expected(lapply(covarepr::cvp_get_vq_params(r$g, r$gd, w$fs, p$gci / w$fs), function(m) m[, 2]), r$g, r$gd)
  }
  expect_identical(vq_quiet(lst_covarep_vq(f, 1.2, 1.9, f0 = 150, verbose = FALSE)), direct(150))
  expect_identical(vq_quiet(lst_covarep_vq(f, 1.2, 1.9, f0 = c(0, 120, NA, 180, 0), verbose = FALSE)), direct(150))
  expect_identical(vq_quiet(lst_covarep_vq(f, 1.2, 1.9, f0 = c(0, NA), verbose = FALSE)),
                   vq_quiet(lst_covarep_vq(f, 1.2, 1.9, verbose = FALSE)))
})

test_that("supplied gci is used as given: seconds or samples, sorted (ledger 6)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  w <- vq_quiet(.cvp_load_wave(f, 1.2, 1.9, fn = "t"))
  p <- vq_quiet(.cvp_gci_pipeline(w$x, w$fs, fn = "t", file = f))
  auto <- vq_quiet(lst_covarep_vq(f, 1.2, 1.9, verbose = FALSE))
  expect_identical(vq_quiet(lst_covarep_vq(f, 1.2, 1.9, gci = p$gci / w$fs, verbose = FALSE)), auto)
  expect_identical(vq_quiet(lst_covarep_vq(f, 1.2, 1.9, gci = rev(p$gci), gci_in_samples = TRUE, verbose = FALSE)), auto)
  # a user list of instants that differs from the detected one gives a different result
  sub <- vq_quiet(lst_covarep_vq(f, 1.2, 1.9, gci = p$gci[seq(1, length(p$gci), by = 2)], gci_in_samples = TRUE, verbose = FALSE))
  expect_false(identical(sub, auto))
  # instants outside the window leave < 2: warning + NULL
  expect_warning(r <- lst_covarep_vq(f, 1.2, 1.9, gci = c(30, 31), verbose = FALSE), "skipped")
  expect_null(r)
})

test_that("beginTime/endTime window the signal and recycle per file (d)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  w <- vq_quiet(.cvp_load_wave(f, 1.2, 1.9, fn = "t"))
  d <- vq_direct(w)
  e <- vql_expected(lapply(d$vq, function(m) m[, 2]), d$r$g, d$r$gd)
  two <- vq_quiet(lst_covarep_vq(c(f, f), beginTime = c(1.2, 0.8), endTime = c(1.9, 1.6), verbose = FALSE))
  expect_length(two, 2L)
  expect_identical(two[[1]], e)
  expect_false(identical(two[[1]], two[[2]]))
})

test_that("no voiced frames: warning + NULL, batch continues, deterministic (e)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  expect_warning(r0 <- lst_covarep_vq(f, beginTime = 0, endTime = 0.5, verbose = FALSE), "no voiced frames|skipped")
  expect_null(r0)
  r <- suppressWarnings(lst_covarep_vq(c(f, f), beginTime = c(0, 1.2), endTime = c(0.5, 1.9), verbose = FALSE))
  expect_length(r, 2L)
  expect_null(r[[1]])
  expect_type(r[[2]], "list")
  sil <- tempfile(fileext = ".wav"); on.exit(unlink(sil), add = TRUE)
  vq_write_wav32(sil, rep(0, 16000), 16000)
  expect_warning(r2 <- lst_covarep_vq(sil, verbose = FALSE), "skipped")
  expect_null(r2)
  a <- vq_quiet(lst_covarep_vq(f, 1.2, 1.9, verbose = FALSE))
  b <- vq_quiet(lst_covarep_vq(f, 1.2, 1.9, verbose = FALSE))
  expect_identical(a, b)
})

test_that("lst_covarep_vq handles missing files gracefully", {
  skip_if_not_installed("covarepr", "0.3.0")
  expect_warning(result <- lst_covarep_vq("nonexistent.wav", verbose = FALSE), "File not found")
  expect_null(result)
})

test_that("instants with a period outside 20-500 Hz give NA summaries (all values 0)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  r <- vq_quiet(lst_covarep_vq(f, 1.2, 1.9, gci = c(0.1, 0.2, 0.3, 0.4), verbose = FALSE))
  expect_true(all(is.na(r[c("NAQ", "QOQ", "H1_H2", "HRF", "PSP")])))
  expect_false(anyNA(r[c("glottal_flow_max", "glottal_flow_min", "glottal_derivative_peak")]))
})

test_that("non-whole sample rate aborts with a hint, per file warning + skip", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  testthat::local_mocked_bindings(
    .cvp_load_wave = function(...) list(x = sin(2 * pi * 100 * (1:8000) / 16000.5), fs = 16000.5)
  )
  expect_warning(r <- lst_covarep_vq(f, verbose = FALSE), "whole number")
  expect_null(r)
})

test_that("lst_covarep_vq validates arguments before the loop", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  expect_error(lst_covarep_vq(f, f0 = -100, verbose = FALSE), "f0 values must be non-negative")
  expect_error(lst_covarep_vq(f, f0 = "invalid", verbose = FALSE), "f0 must be numeric")
  expect_error(lst_covarep_vq(f, gci = "invalid", verbose = FALSE), "gci must be numeric")
  expect_error(lst_covarep_vq(f, gci = c(0.1, NA), verbose = FALSE), "finite and positive")
  expect_error(lst_covarep_vq(f, gci = 0.1, verbose = FALSE), "at least 2")
})

test_that("toFile writes one JSTF file per input (f)", {
  skip_if_not_installed("covarepr", "0.3.0")
  f <- vq_a1(); skip_if(f == "", "Test file not found")
  dir <- withr::local_tempdir()
  paths <- vq_quiet(lst_covarep_vq(f, 1.2, 1.9, toFile = TRUE, outputDirectory = dir, verbose = FALSE))
  expect_true(all(file.exists(paths)))
  expect_match(basename(paths), "\\.cvq$")
  back <- read_jstf(paths)
  expect_false(is.null(back))
})

test_that("lst_covarep_vq function attributes are set (g)", {
  expect_equal(attr(lst_covarep_vq, "ext"), "cvq")
  expect_equal(attr(lst_covarep_vq, "outputType"), "JSTF")
})
