# Tests for Voxit contour tracks

test_that("trk_voxit_contours matches voxitr::voxit_prep", {
  skip_if_not_installed("voxitr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")

  w <- superassp:::.load_wave_exact(wav, fn = "test")
  s <- voxitr::voxit_prep(w$x, w$fs)
  a <- voxitr::voxit_analysis(s, lenient = TRUE)
  out <- trk_voxit_contours(wav, toFile = FALSE, verbose = FALSE)

  expect_s3_class(out, "AsspDataObj")
  expect_true(all(c("f0", "f0_world", "vuv", "vuv_world", "intensity", "sps") %in%
                    names(out)))
  expect_equal(as.numeric(out$f0), as.numeric(s$SAcC$f0))
  expect_equal(as.numeric(out$f0_world), as.numeric(s$f0_parameter$f0))
  expect_equal(as.numeric(out$vuv), as.numeric(s$SAcC$vuv))
  expect_equal(as.numeric(out$vuv_world), as.numeric(s$f0_parameter$vuv))
  expect_equal(as.numeric(out$intensity), 10 * log10(s$spectrum_parameter$linPower))
  expect_equal(as.numeric(out$sps), as.numeric(a$sps))
  expect_equal(attr(out, "sampleRate"), 200)

  out_no_sps <- trk_voxit_contours(wav, include_sps = FALSE,
                                   toFile = FALSE, verbose = FALSE)
  expect_false("sps" %in% names(out_no_sps))
})

test_that("trk_voxit_contours exposes optional spectral tracks and sacc_resynth", {
  skip_if_not_installed("voxitr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")

  w <- superassp:::.load_wave_exact(wav, fn = "test")
  s <- voxitr::voxit_prep(w$x, w$fs, spect_keep = TRUE)
  out <- trk_voxit_contours(wav, spect_keep = TRUE, toFile = FALSE,
                            verbose = FALSE)

  expect_equal(unname(out$spectrogram), unname(t(s$spectrum_parameter$spectrogram)))
  expect_equal(unname(out$aperiodicity), unname(t(s$source_parameter$aperiodicity)))
  expect_equal(attr(out, "fft_size"),
               2L * (nrow(s$spectrum_parameter$spectrogram) - 1L))

  sr <- voxitr::voxit_prep(w$x, w$fs, sacc_resynth = TRUE)
  out_sr <- trk_voxit_contours(wav, sacc_resynth = TRUE, include_sps = FALSE,
                               toFile = FALSE, verbose = FALSE)
  expect_equal(as.numeric(out_sr$f0_world), as.numeric(sr$f0_parameter$f0))
})

test_that("trk_voxit_contours writes SSFF", {
  skip_if_not_installed("voxitr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "Test file not found")
  d <- tempfile("voxitc"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)

  expect_equal(trk_voxit_contours(wav, toFile = TRUE, outputDirectory = d,
                                  verbose = FALSE), 1L)
  expect_true(file.exists(file.path(d, "a1.vxc")))
})
