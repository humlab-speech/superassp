# Tests for SPTK C++ Pitch Tracking Functions (RAPT, SWIPE, REAPER)

test_that("rapt_cpp works with default parameters", {
  test_wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(test_wav == "", "Test file not found")
  audio_obj <- superassp:::av_to_asspDataObj(test_wav)

  result <- superassp:::rapt_cpp(audio_obj)
  expect_named(result, c("f0", "times", "sample_rate", "n_frames"))
  expect_true(is.matrix(result$f0))
  expect_type(result$times, "double")
  expect_type(result$sample_rate, "integer")
  expect_type(result$n_frames, "integer")
  expect_true(result$n_frames > 0)
  expect_equal(nrow(result$f0), result$n_frames)
  expect_true(all(result$times >= 0))
  expect_true(result$sample_rate > 0)
  expect_true(all(result$f0 >= 0))
})

test_that("swipe_cpp works with default parameters", {
  test_wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(test_wav == "", "Test file not found")
  audio_obj <- superassp:::av_to_asspDataObj(test_wav)

  result <- superassp:::swipe_cpp(audio_obj)
  expect_named(result, c("f0", "times", "sample_rate", "n_frames"))
  expect_true(result$n_frames > 0)
  expect_equal(nrow(result$f0), result$n_frames)
})

test_that("reaper_cpp works with default parameters", {
  test_wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(test_wav == "", "Test file not found")
  audio_obj <- superassp:::av_to_asspDataObj(test_wav)

  result <- superassp:::reaper_cpp(audio_obj)
  expect_named(result, c("f0", "times", "sample_rate", "n_frames", "epochs", "n_epochs", "polarity"))
  expect_true(result$n_frames > 0)
  expect_equal(nrow(result$f0), result$n_frames)
  expect_equal(length(result$epochs), result$n_epochs)
  expect_true(result$polarity %in% c("positive", "negative", "unknown"))
})

test_that("pitch trackers accept custom F0 ranges and window shifts", {
  test_wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(test_wav == "", "Test file not found")
  audio_obj <- superassp:::av_to_asspDataObj(test_wav)

  expect_true(superassp:::rapt_cpp(audio_obj, minF = 100, maxF = 500)$n_frames > 0)
  expect_true(superassp:::swipe_cpp(audio_obj, minF = 50, maxF = 250)$n_frames > 0)
  expect_true(superassp:::reaper_cpp(audio_obj, minF = 80, maxF = 350)$n_frames > 0)

  r5 <- superassp:::rapt_cpp(audio_obj, windowShift = 5)
  r20 <- superassp:::rapt_cpp(audio_obj, windowShift = 20)
  expect_gt(r5$n_frames, r20$n_frames)

  expect_true(superassp:::rapt_cpp(audio_obj, voicing_threshold = 0.3)$n_frames > 0)
  expect_true(superassp:::rapt_cpp(audio_obj, voicing_threshold = 0.65)$n_frames > 0)
  expect_true(superassp:::swipe_cpp(audio_obj, voicing_threshold = 0.25)$n_frames > 0)
  expect_true(superassp:::swipe_cpp(audio_obj, voicing_threshold = 0.5)$n_frames > 0)
})

test_that("SPTK C++ functions error handling", {
  expect_error(superassp:::rapt_cpp("not an audio object"), "must be an AsspDataObj")
  expect_error(superassp:::swipe_cpp("not an audio object"), "must be an AsspDataObj")
  expect_error(superassp:::reaper_cpp("not an audio object"), "must be an AsspDataObj")

  test_wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(test_wav == "", "Test file not found")
  audio_obj <- superassp:::av_to_asspDataObj(test_wav)
  audio_obj$audio <- NULL
  expect_error(superassp:::rapt_cpp(audio_obj), "must contain 'audio' track")
})

test_that("SPTK C++ functions produce consistent results", {
  test_wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(test_wav == "", "Test file not found")
  audio_obj <- superassp:::av_to_asspDataObj(test_wav)

  expect_identical(superassp:::rapt_cpp(audio_obj, minF = 60, maxF = 400, windowShift = 10),
                   superassp:::rapt_cpp(audio_obj, minF = 60, maxF = 400, windowShift = 10))
  expect_identical(superassp:::swipe_cpp(audio_obj, minF = 60, maxF = 400, windowShift = 10),
                   superassp:::swipe_cpp(audio_obj, minF = 60, maxF = 400, windowShift = 10))
  expect_identical(superassp:::reaper_cpp(audio_obj, minF = 60, maxF = 400, windowShift = 10),
                   superassp:::reaper_cpp(audio_obj, minF = 60, maxF = 400, windowShift = 10))
})

test_that("SPTK C++ verbose output works", {
  test_wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(test_wav == "", "Test file not found")
  audio_obj <- superassp:::av_to_asspDataObj(test_wav)

  output_rapt <- capture.output(invisible(superassp:::rapt_cpp(audio_obj, verbose = TRUE)), type = "output")
  output_swipe <- capture.output(invisible(superassp:::swipe_cpp(audio_obj, verbose = TRUE)), type = "output")
  output_reaper <- capture.output(invisible(superassp:::reaper_cpp(audio_obj, verbose = TRUE)), type = "output")
  expect_true(any(grepl("Processing", output_rapt)))
  expect_true(any(grepl("Processing", output_swipe)))
  expect_true(any(grepl("Processing", output_reaper)))
})

test_that("SPTK C++ functions handle short audio", {
  test_wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(test_wav == "", "Test file not found")
  audio_obj <- superassp:::av_to_asspDataObj(test_wav)
  n_samples <- round(0.1 * attr(audio_obj, "sampleRate"))
  audio_obj$audio <- audio_obj$audio[1:n_samples, , drop = FALSE]

  expect_true(superassp:::rapt_cpp(audio_obj)$n_frames > 0)
  expect_true(superassp:::swipe_cpp(audio_obj)$n_frames > 0)
  expect_true(superassp:::reaper_cpp(audio_obj)$n_frames > 0)
})

test_that("REAPER epochs are properly ordered", {
  test_wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(test_wav == "", "Test file not found")
  audio_obj <- superassp:::av_to_asspDataObj(test_wav)
  result <- superassp:::reaper_cpp(audio_obj)

  if (result$n_epochs > 1) expect_true(all(diff(result$epochs) > 0))
  if (result$n_epochs > 0) expect_true(all(result$epochs <= max(result$times) + 0.1))
})

test_that("trk_pitch_rapt/swipe/reaper wrappers return valid tracks", {
  test_wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(test_wav == "", "Test file not found")

  r <- trk_pitch_rapt(test_wav, toFile = FALSE, verbose = FALSE)
  expect_true("f0" %in% names(r))
  expect_true(!is.null(attr(r, "sampleRate")))
  expect_gt(nrow(r$f0), 0)

  s <- trk_pitch_swipe(test_wav, toFile = FALSE, verbose = FALSE)
  expect_true("f0" %in% names(s))

  p <- trk_pitch_reaper(test_wav, toFile = FALSE, verbose = FALSE)
  expect_true("f0" %in% names(p))
})
