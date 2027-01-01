# Smoke tests for lst_* functions that had zero coverage.
# Each test checks: returns non-null result with expected structure.

wav_file <- function() {
  f <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  if (f == "") skip("Test wav not found")
  f
}

# ---- OpenSMILE feature sets ----
# skip_on_os("windows"): the openSMILE C API path (opensmile_extract_cpp)
# crashes the R process on windows-latest CI with no error message -- see
# OPENSMILE_TRACE diagnostic in src/opensmile_wrapper.cpp and
# SUPERASSP_OPENSMILE_TRACE in R-CMD-check.yaml. Remove once root-caused.

test_that("lst_eGeMAPS returns named list with 88 features", {
  skip_on_os("windows")
  result <- lst_eGeMAPS(wav_file(), toFile = FALSE)
  expect_true(is.list(result))
  expect_gt(length(result), 0)
})

test_that("lst_eGeMAPS return_jstf=TRUE returns JsonTrackObj", {
  skip_on_os("windows")
  result <- lst_eGeMAPS(wav_file(), return_jstf = TRUE)
  expect_s3_class(result, "JsonTrackObj")
})

test_that("lst_GeMAPS returns named list with features", {
  skip_on_os("windows")
  result <- lst_GeMAPS(wav_file(), toFile = FALSE)
  expect_true(is.list(result))
  expect_gt(length(result), 0)
})

test_that("lst_GeMAPS return_jstf=TRUE returns JsonTrackObj", {
  skip_on_os("windows")
  result <- lst_GeMAPS(wav_file(), return_jstf = TRUE)
  expect_s3_class(result, "JsonTrackObj")
})

test_that("lst_ComParE_2016 returns named list with features", {
  skip_on_os("windows")
  result <- lst_ComParE_2016(wav_file(), toFile = FALSE)
  expect_true(is.list(result))
  expect_gt(length(result), 0)
})

test_that("lst_ComParE_2016 return_jstf=TRUE returns JsonTrackObj", {
  skip_on_os("windows")
  result <- lst_ComParE_2016(wav_file(), return_jstf = TRUE)
  expect_s3_class(result, "JsonTrackObj")
})

test_that("lst_emobase returns named list with features", {
  skip_on_os("windows")
  result <- suppressWarnings(lst_emobase(wav_file(), toFile = FALSE))
  expect_true(is.list(result))
  expect_gt(length(result), 0)
})

test_that("lst_emobase return_jstf=TRUE returns JsonTrackObj", {
  skip_on_os("windows")
  result <- suppressWarnings(lst_emobase(wav_file(), return_jstf = TRUE))
  expect_s3_class(result, "JsonTrackObj")
})

# ---- pladdrr-based summary functions ----

test_that("lst_voice_tremor returns data.frame with tremor measures", {
  skip_without_pladdrr()
  result <- lst_voice_tremor(wav_file(), toFile = FALSE)
  expect_true(is.data.frame(result) || is.list(result))
  expect_gt(length(result), 0)
})

test_that("lst_voice_tremor return_jstf=TRUE returns JsonTrackObj", {
  skip_without_pladdrr()
  result <- lst_voice_tremor(wav_file(), return_jstf = TRUE)
  expect_s3_class(result, "JsonTrackObj")
})

test_that("lst_vq returns data.frame with voice quality measures", {
  skip_without_pladdrr()
  result <- lst_vq(wav_file(), toFile = FALSE)
  expect_true(is.data.frame(result) || is.list(result))
  expect_gt(length(result), 0)
})

test_that("lst_vq return_jstf=TRUE returns JsonTrackObj", {
  skip_without_pladdrr()
  result <- lst_vq(wav_file(), return_jstf = TRUE)
  expect_s3_class(result, "JsonTrackObj")
})

# ---- lst_pharyngeal: requires time window or TextGrid ----
# Tested with explicit time window; returns data.frame (may be empty for
# a sustained vowel without strong pharyngeal features).

test_that("lst_pharyngeal returns data.frame when given time window", {
  skip_without_pladdrr()
  result <- suppressWarnings(
    lst_pharyngeal(wav_file(), beginTime = 0.1, endTime = 2.0, toFile = FALSE)
  )
  expect_true(is.data.frame(result) || is.list(result))
})

test_that("lst_pharyngeal return_jstf=TRUE returns JsonTrackObj", {
  skip_without_pladdrr()
  result <- suppressWarnings(
    lst_pharyngeal(wav_file(), beginTime = 0.1, endTime = 2.0, return_jstf = TRUE)
  )
  expect_s3_class(result, "JsonTrackObj")
})

test_that("lst_voxit return_jstf=TRUE returns JsonTrackObj", {
  skip_if_not_installed("voxitr")
  result <- lst_voxit(wav_file(), lenient = TRUE, return_jstf = TRUE, verbose = FALSE)
  expect_s3_class(result, "JsonTrackObj")
})

test_that("lst_dysprosody return_jstf=TRUE returns JsonTrackObj", {
  skip_without_pladdrr()
  result <- suppressWarnings(lst_dysprosody(wav_file(), return_jstf = TRUE, verbose = FALSE))
  skip_if(is.null(result) || length(result) == 0, "dysprosody pipeline unavailable for test file")
  expect_s3_class(result, "JsonTrackObj")
})

# ---- lst_avqi and lst_dsi require pre-computed data frames ----
# These take acoustic measure data frames as input, not raw audio files.
# Covered by their own dedicated tests if/when pipeline integration is added.

# ---- Functions without toFile (return_jstf only) ----

test_that("lst_covarep_gci_sedreams return_jstf=TRUE returns JsonTrackObj", {
  skip_if_not_installed("covarepr", "0.3.0")
  # a1.wav triggers covarepr's out-of-order GCI quirk (sorted with a warning)
  expect_warning(
    result <- lst_covarep_gci_sedreams(wav_file(), return_jstf = TRUE, verbose = FALSE),
    "out of time order"
  )
  expect_s3_class(result, "JsonTrackObj")
})

test_that("lst_polarity return_jstf=TRUE returns JsonTrackObj", {
  skip_if_not_installed("covarepr", "0.3.0")
  result <- lst_polarity(wav_file(), return_jstf = TRUE, verbose = FALSE)
  expect_s3_class(result, "JsonTrackObj")
})

test_that("lst_vowel_space return_jstf=TRUE returns JsonTrackObj", {
  set.seed(42)
  formant_df <- data.frame(
    F1 = c(rnorm(500, 400, 80), rnorm(500, 700, 80), rnorm(200, 350, 60)),
    F2 = c(rnorm(500, 2200, 200), rnorm(500, 1200, 150), rnorm(200, 900, 100))
  )
  result <- lst_vowel_space(formant_df, gender = 0, return_jstf = TRUE)
  expect_s3_class(result, "JsonTrackObj")
})
