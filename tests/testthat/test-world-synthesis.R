# Tests for WORLD resynthesis

test_that("lst_world_synthesis matches direct worldr synthesis", {
  skip_if_not_installed("worldr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")

  w <- superassp:::.load_wave_exact(wav, fn = "test")
  source <- worldr::harvest(w$x, w$fs, f0_floor = 71, f0_ceil = 800,
                            frame_period = 5)
  fft_size <- superassp:::.resolve_worldr_fft_size(w$fs, 71)
  spectrum <- worldr::cheaptrick(w$x, w$fs, source, q1 = -0.15,
                                 fft_size = fft_size)
  src <- worldr::d4c(w$x, w$fs, source, threshold = 0.85, fft_size = fft_size)
  y <- worldr::synthesis(src, spectrum)

  out <- lst_world_synthesis(wav, toFile = FALSE, verbose = FALSE)
  expect_type(out, "list")
  expect_equal(out$samples, as.numeric(y))
  expect_equal(out$fs, as.numeric(w$fs))
  expect_equal(out$method, "world")
  expect_equal(out$f0_scale, 1)
  expect_equal(out$n_samples, length(y))
})

test_that("lst_world_synthesis supports requiem, seeds and f0_scale", {
  skip_if_not_installed("worldr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")

  w <- superassp:::.load_wave_exact(wav, fn = "test")
  source <- worldr::harvest(w$x, w$fs, f0_floor = 71, f0_ceil = 800,
                            frame_period = 5)
  fft_size <- superassp:::.resolve_worldr_fft_size(w$fs, 71)
  spectrum <- worldr::cheaptrick(w$x, w$fs, source, q1 = -0.15,
                                 fft_size = fft_size)
  src <- worldr::d4c_requiem(w$x, w$fs, source, threshold = 0.85)
  seeds <- worldr::get_seeds_signals(w$fs)
  y <- worldr::synthesis_requiem(src, spectrum, seeds = seeds)

  out <- lst_world_synthesis(wav, requiem = TRUE, seeds = seeds,
                             toFile = FALSE, verbose = FALSE)
  expect_equal(out$samples, as.numeric(y))
  expect_equal(out$method, "requiem")

  src2 <- worldr::d4c(w$x, w$fs, source, threshold = 0.85, fft_size = fft_size)
  src2$f0 <- src2$f0 * 1.5
  y2 <- worldr::synthesis(src2, spectrum)
  out_shift <- lst_world_synthesis(wav, f0_scale = 1.5, toFile = FALSE,
                                   verbose = FALSE)
  expect_equal(out_shift$samples, as.numeric(y2))
  expect_equal(out_shift$f0_scale, 1.5)

  expect_error(lst_world_synthesis(wav, seeds = seeds, verbose = FALSE),
               "only used with")
})

test_that("lst_world_synthesis writes audio files", {
  skip_if_not_installed("worldr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")
  d <- tempfile("woldsyn"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)

  out <- lst_world_synthesis(wav, toFile = TRUE, outputDirectory = d,
                             verbose = FALSE)
  expect_true(file.exists(out))
  expect_equal(tools::file_ext(out), "wav")
  info <- av::av_media_info(out)
  expect_equal(info$audio$sample_rate,
               superassp:::.load_wave_exact(wav, fn = "test")$fs)
})
