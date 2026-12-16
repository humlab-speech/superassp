# trk_covarep_env_te on covarepr's True Envelope. The golden covers cvp_env_te input -> output on a fixed
# spectrum (COVAREP's MCEP chain around env_te is not exported by covarepr, see the function's Details).

et_quiet <- function(expr) withCallingHandlers(expr, warning = function(w) {
  if (grepl("channel 1\\s+only", conditionMessage(w))) invokeRestart("muffleWarning")
})
# Independent re-statement of the wrapper's framing, calling covarepr frame by frame
et_ref <- function(x, fs, frameSize = 30, frameShift = 5, order = 24) {
  L <- round(frameSize / 1000 * fs); hop <- round(frameShift / 1000 * fs)
  n_fft <- max(1024L, as.integer(2^ceiling(log2(L))))
  win <- as.numeric(av::hamming(L))
  nfr <- (length(x) - L) %/% hop + 1L
  E <- lapply(seq_len(nfr), function(i) {
    seg <- x[(i - 1L) * hop + seq_len(L)] * win
    covarepr::cvp_env_te(matrix(stats::fft(c(seg, numeric(n_fft - L))), nrow = 1L), order, 513, 200, 2, 2)$E
  })
  do.call(rbind, E)
}

test_that("trk_covarep_env_te function attributes are set", {
  expect_equal(attr(trk_covarep_env_te, "ext"), "ete")
  expect_equal(attr(trk_covarep_env_te, "tracks"), c("env_te", "env_cc"))
  expect_equal(attr(trk_covarep_env_te, "outputType"), "SSFF")
  expect_equal(attr(trk_covarep_env_te, "nativeFiletypes"), character())
})

test_that("cvp_env_te equals the MATLAB COVAREP golden on the fixed spectrum (b)", {
  skip_if_not_installed("covarepr")
  # No env_te bound is approved in covarepr (helper-bounds-envelope.R has none): covarepr's own
  # test compares E and cc at expect_parity's default, and so do we.
  S <- read_golden("vowel_16k", "env_te_S")
  E <- read_golden("vowel_16k", "env_te_E")
  expect_identical(dim(S), c(3L, 512L))
  r <- covarepr::cvp_env_te(S, 30, 513, 200, 2, 2)
  expect_parity(r$E, E, label = "vowel_16k env_te E")
  expect_identical(r$n, as.vector(read_golden("vowel_16k", "env_te_n")))
  # MATLAB returns cc empty (rows that never converged); the golden file is 0 bytes
  expect_identical(file.size(test_path("golden", "covarep", "vowel_16k", "env_te_cc.bin")), 0)
  expect_identical(dim(r$cc), c(0L, 37L))
})

test_that("trk_covarep_env_te == direct covarepr calls on the framed signal (a, c)", {
  skip_if_not_installed("covarepr")
  s <- vq_case_source("vowel_16k")
  expect_true(file.exists(s$file))
  w <- et_quiet(.cvp_load_wave(s$file, s$begin, s$end, fn = "t"))
  got <- et_quiet(trk_covarep_env_te(s$file, s$begin, s$end, verbose = FALSE))
  E <- et_ref(w$x, w$fs)
  expect_s3_class(got, "AsspDataObj")
  expect_identical(names(got), c("env_te", "env_cc"))
  expect_identical(dim(got$env_te), c(nrow(E), 513L))      # 480-sample frames -> 1024-point DFT
  expect_identical(dim(got$env_cc), c(nrow(E), 25L))
  expect_equal(got$env_te, log10(Mod(E)), tolerance = 1e-12, ignore_attr = TRUE)
  # env_cc: real cepstrum of log|E|; frame 1 against a direct computation
  lm <- log(Mod(E[1, ])); full <- c(lm, rev(lm[2:(length(lm) - 1L)]))
  expect_equal(as.numeric(got$env_cc[1, ]), (Re(stats::fft(full, inverse = TRUE)) / 1024)[1:25], tolerance = 1e-12)
  expect_identical(attr(got, "trackFormats"), c("REAL64", "REAL64"))
  # hop 80 samples at 16 kHz; first frame centre = (480 + 1) / 2 samples
  expect_equal(attr(got, "sampleRate"), 200)
  expect_equal(attr(got, "startTime"), (480 + 1) / 2 / 16000, tolerance = 1e-12)
  expect_equal(attr(got, "origFreq"), 16000)
  expect_equal(attr(got, "endRecord"), nrow(E))
})

test_that("beginTime offsets startTime; cep_order sets env_cc width; frame params are used (c)", {
  skip_if_not_installed("covarepr")
  s <- vq_case_source("vowel_16k")
  x <- et_quiet(trk_covarep_env_te(s$file, 0.25, 0.5, frameSize = 40, frameShift = 10, cep_order = 16, verbose = FALSE))
  expect_equal(attr(x, "startTime"), 0.25 + (640 + 1) / 2 / 16000, tolerance = 1e-12)
  expect_equal(attr(x, "sampleRate"), 100)
  expect_identical(ncol(x$env_cc), 17L)
  # (0.25 s = 4000 samples; 40 ms = 640; hop 160)
  expect_identical(nrow(x$env_te), (4000L - 640L) %/% 160L + 1L)
})

test_that("a1.wav (44.1 kHz): DFT grows to the next power of two above the frame", {
  skip_if_not_installed("covarepr")
  f <- vq_a1()
  skip_if(f == "" || !file.exists(f), "input not found")
  x <- et_quiet(trk_covarep_env_te(f, 1, 1.1, verbose = FALSE))
  expect_identical(ncol(x$env_te), 1025L)                   # 1323-sample frames -> 2048-point DFT
  expect_true(all(is.finite(x$env_te)))
  expect_equal(attr(x, "origFreq"), 44100)
})

test_that("multiple files keep their slots; toFile writes SSFF that reads back (d, f)", {
  skip_if_not_installed("covarepr")
  s <- vq_case_source("vowel_16k")
  res <- et_quiet(trk_covarep_env_te(c(s$file, s$file), beginTime = c(0, 0.25), endTime = c(0.2, 0.45), verbose = FALSE))
  expect_length(res, 2L)
  expect_equal(attr(res[[2]], "startTime"), 0.25 + (480 + 1) / 2 / 16000, tolerance = 1e-12)
  out <- tempfile(); dir.create(out); on.exit(unlink(out, recursive = TRUE), add = TRUE)
  n <- et_quiet(trk_covarep_env_te(s$file, 0, 0.2, toFile = TRUE, outputDirectory = out, verbose = FALSE))
  expect_identical(as.integer(n), 1L)
  p <- file.path(out, sub("\\.wav$", ".ete", basename(s$file)))
  expect_true(file.exists(p))
  back <- read_ssff(p)
  expect_equal(as.numeric(back$env_te), as.numeric(res[[1]]$env_te), tolerance = 1e-12)
})

test_that("short or silent input: warning, NULL slot, batch continues (e)", {
  skip_if_not_installed("covarepr")
  s <- vq_case_source("vowel_16k")
  mk <- function(x, env = parent.frame()) {
    f <- tempfile(fileext = ".wav"); withr::defer(unlink(f), envir = env)
    superassp:::.write_wav_file(f, pmin(pmax(x, -1), 1 - 2^-20) * 2^31, 16000, channels = 1); f
  }
  short <- mk(0.1 * stats::rnorm(300))                      # < one 480-sample frame
  silent <- mk(numeric(4000))                               # every frame fails in covarepr
  msgs <- character()
  res <- withCallingHandlers(
    trk_covarep_env_te(c(short, s$file, silent), 0, 0.2, verbose = FALSE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_equal(sum(grepl("skipped", msgs)), 2L)
  expect_true(any(grepl("shorter than one 30 ms frame", msgs)))
  expect_true(any(grepl("no frame could be estimated", msgs)))
  expect_length(res, 3L)
  expect_null(res[[1]]); expect_null(res[[3]])
  expect_s3_class(res[[2]], "AsspDataObj")
})

test_that("arguments are validated up front", {
  skip_if_not_installed("covarepr")
  s <- vq_case_source("vowel_16k")
  expect_error(trk_covarep_env_te(s$file, frameSize = -1, verbose = FALSE), "frameSize")
  expect_error(trk_covarep_env_te(s$file, frameShift = 0, verbose = FALSE), "frameShift")
  expect_error(trk_covarep_env_te(s$file, cep_order = 2.5, verbose = FALSE), "cep_order")
  expect_error(trk_covarep_env_te(file.path(tempdir(), "no-such.wav"), verbose = FALSE), "do not exist")
})
