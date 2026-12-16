# trk_covarep_iaif(): IAIF via covarepr (recipe a-g, Task 6)

iaif_case_source <- function(id) {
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
iaif_cases <- function(output) {
  d <- list.dirs(test_path("golden", "covarep"), recursive = FALSE, full.names = FALSE)
  d[file.exists(file.path(test_path("golden", "covarep"), d, paste0(output, ".dat")))]
}
iaif_write_wav32 <- function(path, x, fs) {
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
# MATLAB analysed polarity * x. Polarity +1 cases run from the source; -1 cases from an exactly
# inverted copy, so the wrapper's own polarity decision (+1 on it) reproduces MATLAB's input.
iaif_golden_input <- function(id, env = parent.frame()) {
  s <- iaif_case_source(id)
  if (!file.exists(s$file)) return(NULL)
  if (isTRUE(read_golden(id, "polarity") != -1)) return(list(file = s$file, begin = s$begin, end = s$end))
  w <- .cvp_load_wave(s$file, s$begin, s$end, fn = "t")
  f <- tempfile(fileext = ".wav")
  iaif_write_wav32(f, -w$x, w$fs)
  withr::defer(unlink(f), envir = env)
  list(file = f, begin = 0, end = 0)
}
# Mute only the expected informational warnings.
iaif_quiet <- function(expr) withCallingHandlers(expr, warning = function(w) {
  if (grepl("no voiced frames|no tabulated filter|parity with MATLAB|channel 1\\s+only|no polarity decision|out of time order",
            conditionMessage(w))) invokeRestart("muffleWarning")
})
iaif_a1 <- function() system.file("samples", "sustained", "a1.wav", package = "superassp")

# Direct covarepr computation on the loader output, same pipeline as the wrapper.
iaif_direct <- function(w, method, ..., file = "t") {
  if (method == "gci") {
    p <- iaif_quiet(.cvp_gci_pipeline(w$x, w$fs, fn = "t", file = file))
    covarepr::cvp_iaif_gci(p$polarity * w$x, w$fs, p$gci / w$fs, ...)
  } else {
    pol <- iaif_quiet(covarepr::cvp_polarity_reskew(w$x, w$fs))
    covarepr::cvp_iaif_ola(pol * w$x, w$fs, ...)
  }
}

test_that("trk_covarep_iaif == direct covarepr call on the loader output (a)", {
  skip_if_not_installed("covarepr")
  gci_ids <- iaif_cases("iaif_gci_g"); ola_ids <- iaif_cases("iaif_ola_g")
  expect_gte(length(gci_ids), 7L)
  expect_gte(length(ola_ids), 3L)
  for (method in c("gci", "ola")) {
    for (id in if (method == "gci") gci_ids else ola_ids) {
      s <- iaif_case_source(id)
      expect_true(file.exists(s$file), info = paste("input not found for", id))
      if (!file.exists(s$file)) next
      w <- iaif_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
      d <- iaif_direct(w, method)
      got <- iaif_quiet(trk_covarep_iaif(s$file, s$begin, s$end, method = method, verbose = FALSE))
      expect_identical(as.numeric(got$glottal_flow), as.numeric(d$g), info = paste(method, id))
      expect_identical(as.numeric(got$glottal_derivative), as.numeric(d$gd), info = paste(method, id))
    }
  }
})

test_that("trk_covarep_iaif matches MATLAB COVAREP iaif_gci / iaif_ola (b)", {
  skip_if_not_installed("covarepr")
  gci_ids <- iaif_cases("iaif_gci_g"); ola_ids <- iaif_cases("iaif_ola_g")
  expect_gte(length(gci_ids), 7L)
  expect_gte(length(ola_ids), 3L)
  for (id in gci_ids) {
    inp <- iaif_golden_input(id)
    expect_false(is.null(inp), info = paste("input not found for", id))
    if (is.null(inp)) next
    got <- iaif_quiet(trk_covarep_iaif(inp$file, inp$begin, inp$end, method = "gci", verbose = FALSE))
    expect_bound(as.numeric(got$glottal_flow), read_golden(id, "iaif_gci_g"), "gci_g", case = id)
    expect_bound(as.numeric(got$glottal_derivative), read_golden(id, "iaif_gci_gd"), "gci_gd", case = id)
  }
  for (id in ola_ids) {
    inp <- iaif_golden_input(id)
    expect_false(is.null(inp), info = paste("input not found for", id))
    if (is.null(inp)) next
    got <- iaif_quiet(trk_covarep_iaif(inp$file, inp$begin, inp$end, method = "ola", verbose = FALSE))
    expect_bound(as.numeric(got$glottal_flow), read_golden(id, "iaif_ola_g"), "ola_g", case = id)
    expect_bound(as.numeric(got$glottal_derivative), read_golden(id, "iaif_ola_gd"), "ola_gd", case = id)
  }
})

test_that("time convention: one value per sample, rate = fs, start = beginTime (c)", {
  skip_if_not_installed("covarepr")
  for (id in iaif_cases("iaif_gci_g")) {
    inp <- iaif_golden_input(id)
    if (is.null(inp)) next
    got <- iaif_quiet(trk_covarep_iaif(inp$file, inp$begin, inp$end, verbose = FALSE))
    n <- length(read_golden(id, "iaif_gci_g"))
    expect_equal(n_records(got), n, info = id)
    expect_equal(sample_rate(got), jsonlite::read_json(file.path(test_path("golden", "covarep", id), "manifest.json"))$source$fs,
                 info = id)
    expect_equal(start_time(got), inp$begin, tolerance = 1e-12, info = id)
    expect_equal(attr(got, "origFreq"), sample_rate(got), info = id)
    expect_equal(unname(track_formats(got)), rep("REAL64", 2L), info = id)
  }
  f <- iaif_a1(); skip_if(f == "", "Test file not found")
  expect_equal(start_time(iaif_quiet(trk_covarep_iaif(f, 0.3, 1, verbose = FALSE))), 0.3, tolerance = 1e-12)
})

test_that("beginTime/endTime window the signal sample-accurately (d)", {
  skip_if_not_installed("covarepr")
  f <- iaif_a1(); skip_if(f == "", "Test file not found")
  w <- .cvp_load_wave(f, 1.2, 1.9, fn = "t")
  for (method in c("gci", "ola")) {
    d <- iaif_direct(w, method)
    got <- iaif_quiet(trk_covarep_iaif(f, 1.2, 1.9, method = method, verbose = FALSE))
    expect_identical(as.numeric(got$glottal_flow), as.numeric(d$g), info = method)
    expect_equal(n_records(got), length(w$x), info = method)
  }
  two <- iaif_quiet(trk_covarep_iaif(c(f, f), beginTime = c(1.2, 0.5), endTime = c(1.9, 1.5), verbose = FALSE))
  expect_length(two, 2L)
  expect_equal(start_time(two[[2]]), 0.5)
  expect_lt(n_records(two[[1]]), n_records(two[[2]]))
})

test_that("order_vt, order_gl, leaky_coef and hpfilt are forwarded (args)", {
  skip_if_not_installed("covarepr")
  f <- iaif_a1(); skip_if(f == "", "Test file not found")
  w <- .cvp_load_wave(f, 0, 1, fn = "t")
  for (method in c("gci", "ola")) {
    d <- iaif_direct(w, method, p_vt = 14, p_gl = 4, d = 0.95, hpfilt = 0L)
    got <- iaif_quiet(trk_covarep_iaif(f, 0, 1, method = method, order_vt = 14, order_gl = 4,
                                       leaky_coef = 0.95, hpfilt = FALSE, verbose = FALSE))
    expect_identical(as.numeric(got$glottal_flow), as.numeric(d$g), info = method)
    dflt <- iaif_quiet(trk_covarep_iaif(f, 0, 1, method = method, verbose = FALSE))
    expect_false(identical(as.numeric(got$glottal_flow), as.numeric(dflt$glottal_flow)), info = method)
  }
  # hpfilt: TRUE == 1L, integer accepted
  a <- iaif_quiet(trk_covarep_iaif(f, 0, 1, hpfilt = TRUE, verbose = FALSE))
  b <- iaif_quiet(trk_covarep_iaif(f, 0, 1, hpfilt = 1L, verbose = FALSE))
  expect_identical(as.numeric(a$glottal_flow), as.numeric(b$glottal_flow))
  # NULL orders == COVAREP script defaults
  fs <- w$fs
  e <- iaif_quiet(trk_covarep_iaif(f, 0, 1, order_vt = 2 * round(fs / 2000) + 4,
                                   order_gl = 2 * round(fs / 4000), verbose = FALSE))
  expect_identical(as.numeric(a$glottal_flow), as.numeric(e$glottal_flow))
})

test_that("arguments are validated before any file is processed", {
  skip_if_not_installed("covarepr")
  f <- iaif_a1(); skip_if(f == "", "Test file not found")
  expect_error(trk_covarep_iaif(f, leaky_coef = 1.5, verbose = FALSE), "leaky_coef")
  expect_error(trk_covarep_iaif(f, leaky_coef = 0, verbose = FALSE), "leaky_coef")
  expect_error(trk_covarep_iaif(f, leaky_coef = 1, verbose = FALSE), "leaky_coef")
  expect_error(trk_covarep_iaif(f, leaky_coef = NA_real_, verbose = FALSE), "leaky_coef")
  expect_error(trk_covarep_iaif(f, method = "x", verbose = FALSE), "method")
  expect_error(trk_covarep_iaif(f, order_vt = 0, verbose = FALSE), "order_vt")
  expect_error(trk_covarep_iaif(f, order_gl = 2.5, verbose = FALSE), "order_gl")
  expect_error(trk_covarep_iaif(f, hpfilt = NA, verbose = FALSE), "hpfilt")
  expect_error(trk_covarep_iaif(f, hpfilt = -1, verbose = FALSE), "hpfilt")
  # a bad argument must abort even when the first file is fine and the second is missing
  expect_error(trk_covarep_iaif(c(f, "nonexistent.wav"), leaky_coef = 2, verbose = FALSE), "leaky_coef")
  expect_error(trk_covarep_iaif("nonexistent.wav", verbose = FALSE), "do not exist")
})

test_that("failures warn and the batch continues (e)", {
  skip_if_not_installed("covarepr")
  good <- iaif_a1(); skip_if(good == "", "Test file not found")
  short <- tempfile(fileext = ".wav"); silent <- tempfile(fileext = ".wav")
  on.exit(unlink(c(short, silent)), add = TRUE)
  iaif_write_wav32(short, 0.1 * sin(2 * pi * 150 * (0:799) / 16000), 16000)  # 50 ms
  iaif_write_wav32(silent, rep(0, 16000), 16000)
  # silence: no GCIs -> skipped with a warning, NULL slot, batch continues
  msgs <- character()
  r <- withCallingHandlers(
    trk_covarep_iaif(c(silent, good), verbose = FALSE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("no voiced frames", msgs)))
  expect_true(any(grepl("skipped", msgs)))
  expect_true(any(grepl("fewer than 2", msgs)))
  expect_length(r, 2L)
  expect_null(r[[1]])
  expect_s3_class(r[[2]], "AsspDataObj")
  # window past EOF
  expect_warning(r2 <- trk_covarep_iaif(c(good, good), beginTime = c(0, 100), endTime = c(0, 101),
                                        verbose = FALSE), "skipped")
  expect_s3_class(r2[[1]], "AsspDataObj")
  expect_null(r2[[2]])
  # unusable short file keeps its slot
  r3 <- suppressWarnings(trk_covarep_iaif(c(short, good, silent), verbose = FALSE))
  expect_length(r3, 3L)
  expect_identical(vapply(r3, is.null, NA), c(TRUE, FALSE, TRUE))
  # single failing file: NULL
  r4 <- suppressWarnings(trk_covarep_iaif(silent, verbose = FALSE))
  expect_null(r4)
  # toFile counts only successes
  out <- tempfile(); dir.create(out); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  fs <- file.path(out, c("silent.wav", "good.wav"))
  file.copy(c(silent, good), fs)
  n <- suppressWarnings(trk_covarep_iaif(fs, toFile = TRUE, verbose = FALSE))
  expect_equal(n, 1L)
  expect_true(file.exists(file.path(out, "good.glf")))
  expect_false(file.exists(file.path(out, "silent.glf")))
})

test_that("toFile = TRUE round-trips through read_ssff (f)", {
  skip_if_not_installed("covarepr")
  f <- iaif_a1(); skip_if(f == "", "Test file not found")
  out <- tempfile(); dir.create(out); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  mem <- iaif_quiet(trk_covarep_iaif(f, beginTime = 0.5, endTime = 1.5, verbose = FALSE))
  n <- iaif_quiet(trk_covarep_iaif(f, beginTime = 0.5, endTime = 1.5, toFile = TRUE,
                                   outputDirectory = out, verbose = FALSE))
  expect_equal(n, 1L)
  p <- file.path(out, "a1.glf")
  expect_true(file.exists(p))
  back <- read_ssff(p)
  expect_equal(track_names(back), c("glottal_flow", "glottal_derivative"))
  expect_equal(as.numeric(back$glottal_flow), as.numeric(mem$glottal_flow))
  expect_equal(as.numeric(back$glottal_derivative), as.numeric(mem$glottal_derivative))
  expect_equal(sample_rate(back), sample_rate(mem))
  expect_equal(start_time(back), 0.5, tolerance = 1e-9)
  expect_equal(unname(track_formats(back)), rep("REAL64", 2L))
})

test_that("trk_covarep_iaif attributes (g)", {
  expect_equal(attr(trk_covarep_iaif, "ext"), "glf")
  expect_equal(attr(trk_covarep_iaif, "tracks"), c("glottal_flow", "glottal_derivative"))
  expect_equal(attr(trk_covarep_iaif, "outputType"), "SSFF")
  expect_true(all(c("wav", "flac", "mp3") %in% attr(trk_covarep_iaif, "nativeFiletypes")))
  expect_true(all(c("toFile", "explicitExt", "outputDirectory", "method") %in%
                    names(formals(trk_covarep_iaif))))
  expect_equal(eval(formals(trk_covarep_iaif)$method), c("gci", "ola"))
})

test_that("trk_covarep_iaif aborts with an install hint without covarepr", {
  testthat::local_mocked_bindings(covarepr_available = function() FALSE)
  expect_error(trk_covarep_iaif("x.wav"), "covarepr")
})
