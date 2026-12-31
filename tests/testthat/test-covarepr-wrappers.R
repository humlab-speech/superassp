# Wrapper-layer tests for the covarepr-backed functions (recipe in the migration plan).
# Task 3: lst_polarity and .cvp_call().

cvp_case_source <- function(id) {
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
cvp_polarity_cases <- function() {
  d <- list.dirs(test_path("golden", "covarep"), recursive = FALSE, full.names = FALSE)
  d[file.exists(file.path(test_path("golden", "covarep"), d, "polarity.dat"))]
}

test_that("lst_polarity == direct covarepr call on the loader output (a)", {
  skip_if_not_installed("covarepr", "0.3.0")
  expect_gte(length(cvp_polarity_cases()), 8L)
  for (id in cvp_polarity_cases()) {
    s <- cvp_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    w <- suppressWarnings(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
    direct <- suppressWarnings(covarepr::cvp_polarity_reskew(w$x, w$fs))
    got <- suppressWarnings(lst_polarity(s$file, s$begin, s$end, verbose = FALSE))
    expect_identical(got$polarity, as.integer(direct), info = id)
  }
})

test_that("lst_polarity equals MATLAB COVAREP polarity_reskew exactly (b)", {
  skip_if_not_installed("covarepr", "0.3.0")
  expect_gte(length(cvp_polarity_cases()), 8L)
  for (id in cvp_polarity_cases()) {
    s <- cvp_case_source(id)
    expect_true(file.exists(s$file), info = paste("input not found for", id))
    if (!file.exists(s$file)) next
    got <- suppressWarnings(lst_polarity(s$file, s$begin, s$end, verbose = FALSE))
    expect_identical(got$polarity, as.integer(read_golden(id, "polarity")), info = id)
  }
})

test_that("use_maxlpresidual is forwarded to covarepr", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- cvp_case_source("vowel_16k")
  skip_if(s$file == "" || !file.exists(s$file), "input not found")
  w <- .cvp_load_wave(s$file, fn = "t")
  expect_identical(lst_polarity(s$file, use_maxlpresidual = TRUE, verbose = FALSE)$polarity,
                   as.integer(covarepr::cvp_polarity_reskew(w$x, w$fs, use_maxlpresidual = TRUE)))
})

test_that("untabulated rate (12 kHz) warns once per file", {
  skip_if_not_installed("covarepr", "0.3.0")
  s <- cvp_case_source("vowel_12k")
  skip_if(s$file == "" || !file.exists(s$file), "input not found")
  f <- tempfile(fileext = ".wav")  # unique path: the once-per-session key includes it
  on.exit(unlink(f), add = TRUE)
  file.copy(s$file, f)
  msgs <- character()
  run <- function() withCallingHandlers(
    lst_polarity(f, verbose = FALSE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  run(); run()
  expect_equal(sum(grepl("parity with MATLAB COVAREP is not established", msgs, ignore.case = TRUE)), 1L)
})

test_that("silent input gives NA + warning and the batch continues (e)", {
  skip_if_not_installed("covarepr", "0.3.0")
  good <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(good == "", "Test file not found")
  silent <- tempfile(fileext = ".wav")
  on.exit(unlink(silent), add = TRUE)
  superassp:::.write_wav_file(silent, rep(0, 16000), 16000, channels = 1)
  expect_warning(r <- lst_polarity(c(silent, good), verbose = FALSE))
  expect_equal(nrow(r), 2L)
  expect_true(is.na(r$polarity[1]))
  expect_true(r$polarity[2] %in% c(-1L, 1L))
})

test_that("unreadable file warns and yields NA without stopping the batch (e)", {
  skip_if_not_installed("covarepr", "0.3.0")
  good <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(good == "", "Test file not found")
  expect_warning(r <- lst_polarity(c(tempfile(fileext = ".wav"), good), verbose = FALSE), "skipped")
  expect_true(is.na(r$polarity[1]))
  expect_true(r$polarity[2] %in% c(-1L, 1L))
})

test_that(".cvp_call: errors become cli errors naming function and file", {
  skip_if_not_installed("covarepr", "0.3.0")
  expect_error(.cvp_call(stop("boom"), fn = "lst_x", file = "/a/b.wav", fs = 16000),
               "lst_x.*b\\.wav.*boom")
})

test_that(".cvp_call: other warnings are re-signalled via cli", {
  skip_if_not_installed("covarepr", "0.3.0")
  expect_warning(.cvp_call({ warning("odd"); 1 }, fn = "lst_x", file = "f.wav", fs = 16000), "lst_x.*odd")
})

test_that(".cvp_call aborts with an install hint without covarepr", {
  testthat::local_mocked_bindings(covarepr_available = function() FALSE)
  expect_error(.cvp_call(1, fn = "lst_x"), "covarepr")
})

test_that("covarepr-backed trk_* wrappers share one nativeFiletypes value", {
  fns <- c("trk_pitch_srh", "trk_covarep_iaif", "trk_covarep_vq_gci", "trk_covarep_env_te",
           "trk_covarep_mdq", "trk_covarep_gci_se_vq", "trk_peakslope", "trk_covarep_creak",
           "trk_hmpd", "trk_covarep_vad_drugman", "trk_formant_cgdzp")
  for (f in fns) {
    expect_identical(attr(getFromNamespace(f, "superassp"), "nativeFiletypes"), character(), info = f)
  }
})
