# Tests for the worldr/rsacc-backed WORLD and SAcC wrappers

test_that("trk_pitch_harvest and trk_pitch_dio match worldr", {
  skip_if_not_installed("worldr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")

  w <- superassp:::.load_wave_exact(wav, fn = "test")
  h <- worldr::harvest(w$x, w$fs, f0_floor = 60, f0_ceil = 400, frame_period = 10)
  out_h <- trk_pitch_harvest(wav, toFile = FALSE, verbose = FALSE)
  expect_s3_class(out_h, "AsspDataObj")
  expect_equal(as.numeric(out_h$f0), as.numeric(h$f0))
  expect_equal(as.numeric(out_h$voicing), as.numeric(h$vuv))
  expect_equal(attr(out_h, "sampleRate"), 100)

  d <- worldr::dio(w$x, w$fs, f0_floor = 60, f0_ceil = 400, frame_period = 10)
  out_d <- trk_pitch_dio(wav, toFile = FALSE, verbose = FALSE)
  expect_equal(as.numeric(out_d$f0), as.numeric(d$f0))
  expect_equal(as.numeric(out_d$voicing), as.numeric(d$vuv))
  expect_false(identical(as.numeric(out_h$f0), as.numeric(out_d$f0)))

  d2 <- worldr::dio(w$x, w$fs, f0_floor = 60, f0_ceil = 400, frame_period = 10)
  d2$f0 <- worldr::stonemask(w$x, w$fs, d2)
  out_d2 <- trk_pitch_dio(wav, stonemask = TRUE, toFile = FALSE, verbose = FALSE)
  expect_equal(as.numeric(out_d2$f0), as.numeric(d2$f0))
  expect_equal(as.numeric(out_d2$voicing), as.numeric(d2$vuv))
})

test_that("trk_cheap_trick matches worldr cheaptrick and keeps dimensions", {
  skip_if_not_installed("worldr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")

  w <- superassp:::.load_wave_exact(wav, fn = "test")
  source <- worldr::harvest(w$x, w$fs, f0_floor = 60, f0_ceil = 400, frame_period = 5)
  ct <- worldr::cheaptrick(w$x, w$fs, source, q1 = -0.15)
  out <- trk_cheap_trick(wav, toFile = FALSE, verbose = FALSE)

  expect_s3_class(out, "AsspDataObj")
  expect_true("sp" %in% names(out))
  expect_equal(dim(out$sp), c(length(source$f0), nrow(ct$spectrogram)))
  expect_equal(unname(t(out$sp)), unname(ct$spectrogram))
  expect_equal(attr(out, "fft_size"), 2L * (nrow(ct$spectrogram) - 1L))
  expect_true(all(out$sp >= 0))
})

test_that("trk_d4c matches worldr d4c and returns full bins", {
  skip_if_not_installed("worldr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")

  w <- superassp:::.load_wave_exact(wav, fn = "test")
  source <- worldr::harvest(w$x, w$fs, f0_floor = 60, f0_ceil = 400, frame_period = 5)
  ap <- worldr::d4c(w$x, w$fs, source, threshold = 0.85)
  out <- trk_d4c(wav, toFile = FALSE, verbose = FALSE)

  expect_s3_class(out, "AsspDataObj")
  expect_true("aperiodicity" %in% names(out))
  expect_equal(dim(out$aperiodicity), c(length(source$f0), nrow(ap$aperiodicity)))
  expect_equal(unname(t(out$aperiodicity)), unname(ap$aperiodicity))
  expect_true(all(out$aperiodicity >= 0 & out$aperiodicity <= 1))
})

test_that("trk_pitch_sacc matches rsacc", {
  skip_if_not_installed("rsacc")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")

  w <- superassp:::.load_wave_exact(wav, fn = "test")
  s <- rsacc::sacc(w$x, w$fs, hmm_vp = 0.1)
  out <- trk_pitch_sacc(wav, toFile = FALSE, verbose = FALSE)

  expect_s3_class(out, "AsspDataObj")
  expect_true(all(c("f0", "p_voiced") %in% names(out)))
  expect_false("log_posteriors" %in% names(out))
  expect_equal(as.numeric(out$f0), as.numeric(s$f0))
  expect_equal(as.numeric(out$p_voiced), as.numeric(s$p_voiced))
  expect_equal(attr(out, "sampleRate"), 100)

  out_post <- trk_pitch_sacc(wav, include_posteriors = TRUE,
                             toFile = FALSE, verbose = FALSE)
  expect_equal(dim(out_post$log_posteriors), c(length(s$f0), 68L))
  expect_equal(unname(t(out_post$log_posteriors)),
               unname(as.matrix(s$log_posteriors)))
})

test_that("trk_cheap_trick fft_size follows f0_floor at 16 kHz", {
  skip_if_not_installed("worldr")
  skip_if_not_installed("av")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")
  tmp <- tempfile(fileext = ".wav")
  on.exit(unlink(tmp), add = TRUE)
  av::av_audio_convert(wav, tmp, sample_rate = 16000, verbose = FALSE)
  skip_if_not(file.exists(tmp), "Could not resample test file")

  out <- trk_cheap_trick(tmp, toFile = FALSE, verbose = FALSE)
  expect_equal(attr(out, "fft_size"), 1024L)
  expect_equal(ncol(out$sp), 513L)

  w <- superassp:::.load_wave_exact(tmp, fn = "test")
  source <- worldr::harvest(w$x, w$fs, f0_floor = 60, f0_ceil = 400, frame_period = 5)
  ap <- worldr::d4c(w$x, w$fs, source, threshold = 0.85, fft_size = 512L)
  out_d4c <- trk_d4c(tmp, f0_floor = 100, toFile = FALSE, verbose = FALSE)
  expect_equal(unname(t(out_d4c$aperiodicity)), unname(ap$aperiodicity))
})

test_that("trk_cheap_trick and trk_d4c toFile writes SSFF", {
  skip_if_not_installed("worldr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")
  d <- tempfile("worldr"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)

  expect_equal(trk_cheap_trick(wav, toFile = TRUE, explicitExt = "sp",
                               outputDirectory = d, verbose = FALSE), 1L)
  expect_equal(trk_d4c(wav, toFile = TRUE, explicitExt = "ap",
                       outputDirectory = d, verbose = FALSE), 1L)
  expect_true(file.exists(file.path(d, "a1.sp")))
  expect_true(file.exists(file.path(d, "a1.ap")))

  expect_equal(trk_intensity_world(wav, toFile = TRUE, explicitExt = "wint",
                                   outputDirectory = d, verbose = FALSE), 1L)
  expect_true(file.exists(file.path(d, "a1.wint")))
})

test_that("trk_pitch_harvest and trk_pitch_dio can omit voicing", {
  skip_if_not_installed("worldr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")

  expect_identical(names(trk_pitch_harvest(wav, include_voicing = FALSE,
                                          toFile = FALSE, verbose = FALSE)),
                   "f0")
  expect_identical(names(trk_pitch_dio(wav, include_voicing = FALSE,
                                      toFile = FALSE, verbose = FALSE)),
                   "f0")
})

test_that("trk_pitch_dio passes channels_in_octave and target_fs to worldr", {
  skip_if_not_installed("worldr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")

  w <- superassp:::.load_wave_exact(wav, fn = "test")
  d <- worldr::dio(w$x, w$fs, f0_floor = 60, f0_ceil = 400, frame_period = 10,
                   channels_in_octave = 4, target_fs = 8000)
  out <- trk_pitch_dio(wav, channels_in_octave = 4, target_fs = 8000,
                       toFile = FALSE, verbose = FALSE)
  expect_equal(as.numeric(out$f0), as.numeric(d$f0))
})

test_that("trk_d4c exposes Requiem band aperiodicity", {
  skip_if_not_installed("worldr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")

  w <- superassp:::.load_wave_exact(wav, fn = "test")
  source <- worldr::harvest(w$x, w$fs, f0_floor = 60, f0_ceil = 400, frame_period = 5)
  ap <- worldr::d4c_requiem(w$x, w$fs, source, threshold = 0.85)
  out <- trk_d4c(wav, requiem = TRUE, toFile = FALSE, verbose = FALSE)

  expect_true("band_aperiodicity" %in% names(out))
  expect_false("aperiodicity" %in% names(out))
  expect_equal(dim(out$band_aperiodicity),
               c(length(source$f0), nrow(ap$band_aperiodicity)))
  expect_equal(unname(t(out$band_aperiodicity)),
               unname(ap$band_aperiodicity))
})

test_that("trk_intensity_world matches worldr envelope_power", {
  skip_if_not_installed("worldr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")

  w <- superassp:::.load_wave_exact(wav, fn = "test")
  source <- worldr::harvest(w$x, w$fs, f0_floor = 71, f0_ceil = 800, frame_period = 5)
  p <- worldr::envelope_power(w$x, w$fs, source)
  out <- trk_intensity_world(wav, toFile = FALSE, verbose = FALSE)

  expect_s3_class(out, "AsspDataObj")
  expect_true("intensity" %in% names(out))
  expect_equal(as.numeric(out$intensity), 10 * log10(p))
  expect_equal(attr(out, "sampleRate"), 200)
  expect_equal(attr(out, "fft_size"), as.integer(superassp:::.worldr_fft_size(w$fs, 71)))
  expect_equal(as.numeric(trk_intensity_world(wav, dB = FALSE, toFile = FALSE,
                                              verbose = FALSE)$intensity),
               as.numeric(p))
})
