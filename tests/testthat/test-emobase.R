sample_file <- function(f) {
  system.file("samples", "sustained", f, package = "superassp", mustWork = TRUE)
}
emobase_conf <- function(f) {
  system.file("opensmile", "config", "emobase", f, package = "superassp", mustWork = TRUE)
}

test_that("lst_emobase matches SMILExtract", {
  skip_on_os("windows")
  expect_golden(lst_emobase(sample_file("a1.wav")), "a1")
  expect_golden(lst_emobase(golden_file("stereo16k.wav")), "stereo16k")
  expect_golden(lst_emobase(golden_file("pcm24.wav")), "pcm24")
  expect_golden(lst_emobase(sample_file("a1.wav"), beginTime = 1, endTime = 2), "a1_1to2")
})

test_that("same samples in any container give the same values", {
  skip_on_os("windows")
  ref <- lst_emobase(sample_file("a1.wav"))
  for (f in c("a2.flac", "a3.au", "a32b.wav", "a4.aiff", "a5.nist", "a9.kay", "a64b.wav")) {
    expect_equal(lst_emobase(sample_file(f)), ref, info = f)
  }
  win <- lst_emobase(sample_file("a1.wav"), beginTime = 0.01234, endTime = 1.98765)
  for (f in c("a2.flac", "a64b.wav", "a4.aiff")) {
    expect_equal(lst_emobase(sample_file(f), beginTime = 0.01234, endTime = 1.98765), win, info = f)
  }
})

test_that("the emobase window rule equals libassp's on WAV", {
  a1 <- sample_file("a1.wav")
  for (w in list(c(1, 2), c(0.01234, 1.98765), c(0.5, 0.6), c(1.00001, 2.99999), c(1.5, 0),
                 c(0.07, 0.29), c(0.1, 0.7), c(0.57, 1.13))) {
    expect_identical(length(superassp:::.emobase_window(a1, w[1], w[2])$samples),
                     nrow(read_audio(a1, w[1], w[2])$audio),
                     info = paste(w, collapse = "-"))
  }
})

test_that("unusable input fails clearly", {
  skip_on_os("windows")
  a1 <- sample_file("a1.wav")
  expect_error(lst_emobase(a1, beginTime = 100), "window")
  expect_error(lst_emobase(a1, beginTime = 2, endTime = 1), "window")
  expect_error(lst_emobase(a1, beginTime = 1, endTime = 1.02), "too short")
})

test_that("the external config processes like emobase.conf", {
  body <- function(f) {
    x <- readLines(emobase_conf(f), warn = FALSE, encoding = "latin1")
    x <- x[which(x == "[fr40:cFramer]"):grep("^Percentiles.iqr", x, useBytes = TRUE)]
    x[nzchar(x)]
  }
  expect_identical(body("emobase_external.conf"), body("emobase.conf"))
})

test_that("bad time limits are reported as such", {
  a1 <- sample_file("a1.wav")
  expect_error(lst_emobase(a1, beginTime = 1, endTime = 1), "window")
  expect_error(lst_emobase(a1, beginTime = -1), "window")
  expect_error(lst_emobase(a1, endTime = -1), "window")
  expect_error(lst_emobase(a1, beginTime = NA), "window")
  expect_error(lst_emobase(a1, beginTime = c(0, 1)), "window")
})

test_that("the off-platform golden bound tolerates noise in near-zero features only", {
  expect_true(golden_close(c(1.00001, -2.5e-11), c(1, -1.4e-11)))
  expect_false(golden_close(c(1.001, -1.4e-11), c(1, -1.4e-11)))
})

test_that("float WAV is scaled as SMILExtract scales it", {
  skip_on_os("windows")
  expect_golden(lst_emobase(golden_file("float32.wav")), "float32")
})

test_that("a window of a 24-bit file equals those samples on their own", {
  skip_on_os("windows")
  full <- golden_file("pcm24.wav")
  cut <- tempfile(fileext = ".wav")
  x <- av::read_audio_bin(full)[(0.2 * 44100 + 1):(0.6 * 44100 + 1)]
  # 24-bit RIFF of exactly those samples
  b <- writeBin(as.integer(x), raw(), size = 4, endian = "little")
  b <- b[-seq(1, length(b), 4)]
  head <- readBin(full, "raw", 44)
  head[5:8] <- writeBin(36L + length(b), raw(), size = 4, endian = "little")
  head[41:44] <- writeBin(length(b), raw(), size = 4, endian = "little")
  writeBin(c(head, b), cut)
  expect_equal(lst_emobase(full, beginTime = 0.2, endTime = 0.6), lst_emobase(cut))
})

test_that("lst_emobase leaves LC_NUMERIC alone", {
  skip_on_os("windows")
  Sys.setlocale("LC_NUMERIC", "C")
  lst_emobase(sample_file("a1.wav"))
  expect_identical(Sys.getlocale("LC_NUMERIC"), "C")
})

test_that("the cross-platform bound rejects another signal's values", {
  g <- function(case) {
    as.numeric(read.csv(golden_file(paste0(case, ".csv")), colClasses = "character")$value)
  }
  expect_true(golden_similar(g("a1"), g("a1")))
  expect_false(golden_similar(g("a1_1to2"), g("a1")))
})
