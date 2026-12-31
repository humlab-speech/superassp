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
  expect_identical(length(w$x), as.integer(round(1 * 16000) - round(0.5 * 16000)))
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
  testthat::local_mocked_bindings(covarepr_available = function() TRUE, .covarepr_version = function() package_version("0.3.0"), .package = "superassp")
  expect_true(superassp:::.require_covarepr("x"))
})

test_that(".require_covarepr passes when the version is unreadable", {
  testthat::local_mocked_bindings(covarepr_available = function() TRUE, .covarepr_version = function() NULL, .package = "superassp")
  expect_true(superassp:::.require_covarepr("x"))
})

test_that(".require_covarepr aborts below the minimum version", {
  testthat::local_mocked_bindings(covarepr_available = function() TRUE, .package = "superassp")
  testthat::local_mocked_bindings(.covarepr_version = function() package_version("0.2.1"), .package = "superassp")
  expect_error(superassp:::.require_covarepr("x"), "0.3.0")
  testthat::local_mocked_bindings(.covarepr_version = function() package_version("0.3.0"), .package = "superassp")
  expect_true(superassp:::.require_covarepr("x"))
})

write_float_wav <- function(path, x, fs) {
  con <- file(path, "wb"); on.exit(close(con))
  w32 <- function(i) writeBin(as.integer(i), con, size = 4L, endian = "little")
  w16 <- function(i) writeBin(as.integer(i), con, size = 2L, endian = "little")
  writeChar("RIFF", con, eos = NULL); w32(36L + 4L * length(x))
  writeChar("WAVEfmt ", con, eos = NULL); w32(16L); w16(3L); w16(1L)
  w32(fs); w32(fs * 4L); w16(4L); w16(32L)
  writeChar("data", con, eos = NULL); w32(4L * length(x))
  writeBin(as.numeric(x), con, size = 4L, endian = "little")
  invisible(path)
}

test_that("24-bit windows: begin/end, end = 0, over-long end all equal the base-R slice", {
  skip_if_not_installed("av")
  f <- tempfile(fileext = ".wav"); on.exit(unlink(f))
  write_pcm_wav(f, synth_int(32000, 24L), 16000L, 24L)
  ref <- ref_decode_pcm_wav(f)$x[, 1] / 2^23
  n <- length(ref)
  w <- superassp:::.cvp_load_wave(f, begin = 0.5, end = 1, fn = "t")
  expect_equal(as.vector(w$x), ref[8001:16000], tolerance = 0)
  w <- superassp:::.cvp_load_wave(f, begin = 1.5, end = 0, fn = "t")
  expect_equal(as.vector(w$x), ref[24001:n], tolerance = 0)
  w <- superassp:::.cvp_load_wave(f, begin = 1.5, end = 99, fn = "t")
  expect_equal(as.vector(w$x), ref[24001:n], tolerance = 0)
})

test_that("empty windows abort on both paths", {
  skip_if_not_installed("av")
  for (bits in c(16L, 24L)) {
    f <- tempfile(fileext = ".wav")
    write_pcm_wav(f, synth_int(16000, bits), 16000L, bits)
    expect_error(superassp:::.cvp_load_wave(f, begin = 5, fn = "t"), "no samples", info = as.character(bits))
    expect_error(superassp:::.cvp_load_wave(f, begin = 0.8, end = 0.5, fn = "t"), "empty window", info = as.character(bits))
    expect_error(superassp:::.cvp_load_wave(f, begin = 0.5, end = 0.5, fn = "t"), "empty window", info = as.character(bits))
    unlink(f)
  }
})

test_that("24-bit stereo gives channel 1 and one warning", {
  skip_if_not_installed("av")
  f <- tempfile(fileext = ".wav"); on.exit(unlink(f))
  write_pcm_wav(f, synth_int(4000, 24L, ch = 2L), 16000L, 24L)
  ref <- ref_decode_pcm_wav(f)$x[, 1] / 2^23
  expect_warning(out <- superassp:::.cvp_load_wave(f, fn = "t24s"), "channel", ignore.case = TRUE)
  expect_equal(as.vector(out$x), ref, tolerance = 0)
})

test_that("float WAV is decoded at full scale", {
  skip_if_not_installed("av")
  f <- tempfile(fileext = ".wav"); on.exit(unlink(f))
  x <- 0.5 * sin(2 * pi * 300 * seq_len(4000) / 16000)
  write_float_wav(f, x, 16000L)
  out <- tryCatch(superassp:::.cvp_load_wave(f, fn = "t"), error = function(e) NULL)
  skip_if(is.null(out), "float WAV not decodable here")
  expect_equal(as.vector(out$x), as.vector(as.numeric(writeBin(x, raw(), size = 4L) |> readBin("numeric", length(x), size = 4L))), tolerance = 1e-6)
})

test_that("FLAC (lossless, via av) is not narrowed", {
  skip_if_not_installed("av")
  w <- tempfile(fileext = ".wav"); fl <- tempfile(fileext = ".flac"); on.exit(unlink(c(w, fl)))
  write_pcm_wav(w, synth_int(4000, 16L), 16000L, 16L)
  ok <- tryCatch({ av::av_audio_convert(w, fl, verbose = FALSE); TRUE }, error = function(e) FALSE)
  skip_if(!ok, "FLAC encoder unavailable")
  ref <- ref_decode_pcm_wav(w)$x[, 1] / 32768
  out <- superassp:::.cvp_load_wave(fl, fn = "t")
  expect_equal(as.vector(out$x), ref, tolerance = 0)
})

test_that("24-bit FLAC keeps full resolution", {
  skip_if_not_installed("av")
  ff <- Sys.which("ffmpeg"); skip_if(!nzchar(ff), "ffmpeg CLI unavailable")
  w <- tempfile(fileext = ".wav"); fl <- tempfile(fileext = ".flac"); on.exit(unlink(c(w, fl)))
  write_pcm_wav(w, synth_int(4000, 24L), 16000L, 24L)
  st <- system2(ff, c("-v", "error", "-y", "-i", w, "-c:a", "flac", "-sample_fmt", "s32",
                      "-bits_per_raw_sample", "24", fl))
  skip_if(st != 0 || !file.exists(fl), "FLAC 24-bit encode failed")
  ref <- ref_decode_pcm_wav(w)$x[, 1] / 2^23
  out <- superassp:::.cvp_load_wave(fl, fn = "t")
  expect_equal(as.vector(out$x), ref, tolerance = 0)
})

test_that("av route surfaces the real error for missing/corrupt files", {
  skip_if_not_installed("av")
  # .cvp_route() cannot probe these, so they take the av route.
  expect_error(superassp:::.cvp_load_wave(file.path(tempdir(), "nope.wav"), fn = "t"),
               "No such file|cannot find the file")
  bad <- tempfile(fileext = ".wav"); on.exit(unlink(bad))
  writeLines("this is not a wav file", bad)
  expect_error(superassp:::.cvp_load_wave(bad, fn = "t"), "Invalid data")
})

test_that("assp route propagates read_audio() errors unchanged", {
  skip_if_not_installed("av")
  f <- tempfile(fileext = ".wav"); on.exit(unlink(f))
  write_pcm_wav(f, synth_int(16000, 16L), 16000L, 16L)
  expect_identical(superassp:::.cvp_route(f)$route, "assp")
  testthat::local_mocked_bindings(
    read_audio = function(...) stop("boom from read_audio"), .package = "superassp")
  expect_error(superassp:::.cvp_load_wave(f, fn = "t"), "boom from read_audio", fixed = TRUE)
})

test_that("32-bit WAV is exact", {
  skip_if_not_installed("av")
  f <- tempfile(fileext = ".wav"); on.exit(unlink(f))
  write_pcm_wav(f, synth_int(4000, 32L), 16000L, 32L)
  ref <- ref_decode_pcm_wav(f)$x[, 1] / 2^31
  out <- superassp:::.cvp_load_wave(f, fn = "t")
  expect_equal(as.vector(out$x), ref, tolerance = 0)
})

test_that("16-bit over-long end clamps to EOF (same as the av path)", {
  skip_if_not_installed("av")
  f <- tempfile(fileext = ".wav"); on.exit(unlink(f))
  write_pcm_wav(f, synth_int(32000, 16L), 16000L, 16L)
  ref <- ref_decode_pcm_wav(f)$x[, 1] / 32768
  w <- superassp:::.cvp_load_wave(f, begin = 1.5, end = 99, fn = "t")
  expect_equal(as.vector(w$x), ref[24001:32000], tolerance = 0)
})

test_that("16-bit (ASSP route) and 24-bit (av route) windows agree in count and values", {
  skip_if_not_installed("av")
  fs <- 16000L
  x24 <- synth_int(32000, 24L)
  x16 <- round(x24 / 256)                       # same signal at 16 bits
  f16 <- tempfile(fileext = ".wav"); f24 <- tempfile(fileext = ".wav"); on.exit(unlink(c(f16, f24)))
  write_pcm_wav(f16, x16, fs, 16L); write_pcm_wav(f24, x24, fs, 24L)
  for (win in list(c(0.5, 1), c(0.3, 0.7), c(0.2501, 1.3333), c(0, 0.5), c(1, 0))) {
    a <- superassp:::.cvp_load_wave(f16, win[1], win[2], fn = "t")$x
    b <- superassp:::.cvp_load_wave(f24, win[1], win[2], fn = "t")$x
    i0 <- round(win[1] * fs) + 1
    i1 <- if (win[2] > 0) round(win[2] * fs) else nrow(x16)
    info <- paste(win, collapse = "-")
    expect_identical(length(a), length(b), info = info)
    expect_identical(length(a), as.integer(i1 - i0 + 1), info = info)
    expect_equal(a, as.vector(x16[i0:i1, 1]) / 32768, tolerance = 0, info = info)
    expect_equal(b, as.vector(x24[i0:i1, 1]) / 2^23, tolerance = 0, info = info)
  }
})
