# .cvp_load_wave: full-resolution, channel-1, [-1, 1] waveform for covarepr

write_pcm_wav <- function(path, x, fs, bits) {
  # x: numeric matrix of integer sample values (frames x channels)
  x <- as.matrix(x); ch <- ncol(x); bytes <- bits %/% 8L
  v <- as.vector(t(x)); v[v < 0] <- v[v < 0] + 2^bits
  raw_data <- as.raw(unlist(lapply(v, function(s) {
    as.integer((s %/% 256^(0:(bytes - 1L))) %% 256)
  })))
  con <- file(path, "wb"); on.exit(close(con))
  w32 <- function(i) writeBin(as.integer(i), con, size = 4L, endian = "little")
  w16 <- function(i) writeBin(as.integer(i), con, size = 2L, endian = "little")
  writeChar("RIFF", con, eos = NULL); w32(36L + length(raw_data))
  writeChar("WAVEfmt ", con, eos = NULL); w32(16L); w16(1L); w16(ch)
  w32(fs); w32(fs * ch * bytes); w16(ch * bytes); w16(bits)
  writeChar("data", con, eos = NULL); w32(length(raw_data)); writeBin(raw_data, con)
  invisible(path)
}

synth_int <- function(n, bits, ch = 1L, seed = 1) {
  set.seed(seed)
  mx <- 2^(bits - 1) - 1
  m <- sapply(seq_len(ch), function(k)
    round(0.6 * mx * sin(2 * pi * 220 * k * seq_len(n) / 16000) + runif(n, -0.1, 0.1) * mx))
  matrix(m, ncol = ch)
}

test_that("16-bit load equals ref / 32768 exactly", {
  skip_if_not_installed("av")
  f <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(f == "", "sample not found")
  ref <- ref_decode_pcm_wav(f)
  out <- superassp:::.cvp_load_wave(f, fn = "t")
  expect_equal(out$fs, ref$fs)
  expect_identical(as.vector(out$x), as.vector(ref$x[, 1]) / 32768)
  expect_true(all(abs(out$x) <= 1))
})

test_that("24- and 32-bit keep full resolution", {
  skip_if_not_installed("av")
  for (bits in c(24L, 32L)) {
    f <- tempfile(fileext = ".wav"); on.exit(unlink(f), add = TRUE)
    write_pcm_wav(f, synth_int(4000, bits), 16000L, bits)
    ref <- ref_decode_pcm_wav(f)
    out <- superassp:::.cvp_load_wave(f, fn = "t")
    expect_equal(as.vector(out$x), as.vector(ref$x[, 1]) / 2^(bits - 1), tolerance = 0, info = as.character(bits))
    expect_gt(length(unique(round(out$x * 32768) - out$x * 32768)), 50)  # not int16-quantised
  }
})

test_that("stereo gives channel 1 and one warning", {
  skip_if_not_installed("av")
  f <- tempfile(fileext = ".wav"); on.exit(unlink(f))
  write_pcm_wav(f, synth_int(4000, 16L, ch = 2L), 16000L, 16L)
  ref <- ref_decode_pcm_wav(f)
  expect_warning(out <- superassp:::.cvp_load_wave(f, fn = "t"), "channel", ignore.case = TRUE)
  expect_identical(as.vector(out$x), as.vector(ref$x[, 1]) / 32768)
})

test_that("begin/end window equals slice of full decode", {
  skip_if_not_installed("av")
  f <- tempfile(fileext = ".wav"); on.exit(unlink(f))
  write_pcm_wav(f, synth_int(32000, 16L), 16000L, 16L)
  full <- superassp:::.cvp_load_wave(f, fn = "t")
  w <- superassp:::.cvp_load_wave(f, begin = 0.5, end = 1, fn = "t")
  expect_lte(abs(length(w$x) - round(0.5 * 16000)), 1)
  i <- round(0.5 * 16000) + seq_along(w$x)
  expect_identical(as.vector(w$x), as.vector(full$x[i]))
})

test_that("lossy input warns", {
  skip_if_not_installed("av")
  f <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(f == "", "sample not found")
  m <- tempfile(fileext = ".mp3"); on.exit(unlink(m))
  av::av_audio_convert(f, m, verbose = FALSE)
  expect_warning(superassp:::.cvp_load_wave(m, fn = "t"), "lossy")
})

test_that(".require_covarepr names covarepr when absent", {
  testthat::local_mocked_bindings(covarepr_available = function() FALSE, .package = "superassp")
  expect_error(superassp:::.require_covarepr("x"), "covarepr")
  testthat::local_mocked_bindings(covarepr_available = function() TRUE, .package = "superassp")
  expect_true(superassp:::.require_covarepr("x"))
})
