# lst_polarity(): RESKEW via covarepr

test_that("lst_polarity returns data.frame(file, polarity) with +/-1 integers", {
  skip_if_not(covarepr_available(), "covarepr not installed")
  f <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(f == "", "Test file not found")
  r <- lst_polarity(f, verbose = FALSE)
  expect_s3_class(r, "data.frame")
  expect_named(r, c("file", "polarity"))
  expect_identical(r$file, "a1.wav")
  expect_type(r$polarity, "integer")
  expect_true(r$polarity %in% c(-1L, 1L))
})

test_that("lst_polarity handles multiple files and recycles time windows", {
  skip_if_not(covarepr_available(), "covarepr not installed")
  f <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(f == "", "Test file not found")
  r <- lst_polarity(c(f, f), beginTime = c(0, 0.5), endTime = c(0.5, 1), verbose = FALSE)
  expect_equal(nrow(r), 2L)
  expect_true(all(r$polarity %in% c(-1L, 1L)))
})

test_that("lst_polarity rejects toFile", {
  expect_error(lst_polarity("x.wav", toFile = TRUE, verbose = FALSE), "toFile")
})

test_that("lst_polarity return_jstf = TRUE returns a JSTF object", {
  skip_if_not(covarepr_available(), "covarepr not installed")
  f <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(f == "", "Test file not found")
  r <- lst_polarity(f, return_jstf = TRUE, verbose = FALSE)
  expect_s3_class(r, "JsonTrackObj")
})

test_that("lst_polarity is antisymmetric under full-signal inversion", {
  skip_if_not(covarepr_available(), "covarepr not installed")
  f <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(f == "", "Test file not found")
  w <- .cvp_load_wave(f, fn = "t")
  inv <- tempfile(fileext = ".wav")
  on.exit(unlink(inv), add = TRUE)
  superassp:::.write_wav_file(inv, pmin(-w$x * 2^31, 2^31 - 1), w$fs, channels = 1)
  expect_equal(lst_polarity(inv, verbose = FALSE)$polarity,
               -lst_polarity(f, verbose = FALSE)$polarity)
})
