# Tests for lst_voxit() through voxitr.

test_that("lst_voxit matches voxitr on superassp samples", {
  skip_if_not_installed("voxitr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "sample wav not found")

  w <- superassp:::.load_wave_exact(wav, fn = "test")
  a <- voxitr::voxit_analysis(voxitr::voxit_prep(w$x, w$fs), lenient = TRUE)
  out <- lst_voxit(wav, lenient = TRUE, verbose = FALSE)

  core <- c("f0Mean", "f0Range95percent", "f0Entropy", "f0MeanAbsVelocity",
            "f0MeanAbsAccel", "PauseCount", "PauseRate", "PauseDutyCycle",
            "MeanPauseDuration", "ComplexityAllPauses", "ComplexitySyllables",
            "ComplexityPhrases", "IntensitySegmentRange95percent",
            "IntensityMeanAbsVelocity", "IntensityMeanAbsAccel", "Dynamism")
  expect_identical(names(out), core)
  for (nm in core) expect_equal(out[[nm]], a[[nm]], info = nm)
})

test_that("lst_voxit reports non-lenient Voxit failures as all-NA measures", {
  skip_if_not_installed("voxitr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "sample wav not found")

  expect_warning(out <- lst_voxit(wav, verbose = FALSE), "single voiced stretch")
  expect_identical(names(out), c(
    "f0Mean", "f0Range95percent", "f0Entropy", "f0MeanAbsVelocity", "f0MeanAbsAccel",
    "PauseCount", "PauseRate", "PauseDutyCycle", "MeanPauseDuration",
    "ComplexityAllPauses", "ComplexitySyllables", "ComplexityPhrases",
    "IntensitySegmentRange95percent", "IntensityMeanAbsVelocity",
    "IntensityMeanAbsAccel", "Dynamism"))
  expect_true(all(is.na(unlist(out))))
})

test_that("lst_voxit reads legacy and Gentle alignment formats and Drift", {
  skip_if_not_installed("voxitr")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "sample wav not found")

  legacy <- tempfile(fileext = ".csv")
  gentle <- tempfile(fileext = ".csv")
  drift <- tempfile(fileext = ".csv")
  on.exit(unlink(c(legacy, gentle, drift)), add = TRUE)
  writeLines(c("word,start,end", "one,0.0,0.2", "two,0.4,0.6"), legacy)
  writeLines(c("one,one,0.0,0.2", "two,two,0.4,0.6"), gentle)
  writeLines(c("time,F0", paste0(sprintf("%.2f", 0:100 * 0.01), ",120")), drift)

  g1 <- superassp:::.voxit_read_gentle(legacy)
  g2 <- superassp:::.voxit_read_gentle(gentle)
  expect_equal(g1$start, c(0, 0.4))
  expect_equal(g1$end, c(0.2, 0.6))
  expect_equal(g2$start, c(0, 0.4))
  expect_equal(g2$end, c(0.2, 0.6))

  out1 <- lst_voxit(wav, alignmentFiles = legacy, lenient = TRUE, verbose = FALSE)
  expect_true("wpm" %in% names(out1))
  expect_true("GentlePauseCount" %in% names(out1))

  out2 <- lst_voxit(wav, alignmentFiles = gentle, driftFiles = drift,
                    lenient = TRUE, verbose = FALSE)
  expect_true("GentleComplexityAllPauses" %in% names(out2))
  expect_true("Driftf0Mean" %in% names(out2))
  expect_equal(out2$Driftf0Mean, 120)

  full <- lst_voxit(wav, lenient = TRUE, full = TRUE, verbose = FALSE)
  expect_true(all(c("f0Range", "f0Kurtosis", "IntensityMean",
                    "Corrf0Intensity", "PauseCount100") %in% names(full)))
  expect_false("wpm" %in% names(full))
})

test_that("lst_voxit writes JSTF and handles multiple files", {
  skip_if_not_installed("voxitr")
  files <- system.file("samples", "sustained", c("a1.wav", "a32b.wav"),
                       package = "superassp")
  skip_if(length(files) < 2 || any(files == ""), "sample wavs not found")
  d <- tempfile("voxit"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)

  out <- lst_voxit(files, lenient = TRUE, toFile = TRUE, explicitExt = "vxt",
                   outputDirectory = d, verbose = FALSE, parallel = FALSE)
  expect_type(out, "character")
  expect_equal(length(out), 2L)
  expect_true(all(file.exists(out)))
  expect_s3_class(read_jstf(out[[1]]), "JsonTrackObj")

  objs <- lst_voxit(files, lenient = TRUE, return_jstf = TRUE,
                    verbose = FALSE, parallel = FALSE)
  expect_length(objs, 2L)
  expect_s3_class(objs[[1]], "JsonTrackObj")
})
