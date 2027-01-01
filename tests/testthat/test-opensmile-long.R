test_that("feature sets handle audio longer than 4.4 s", {
  skip_on_os("windows")
  long <- golden_long_wav()
  expect_golden(lst_GeMAPS(long), "gemaps_long")
  expect_golden(lst_eGeMAPS(long), "egemaps_long")
  expect_golden(lst_ComParE_2016(long), "compare_long")
})

test_that("openSMILE calls leave LC_NUMERIC alone", {
  skip_on_os("windows")
  Sys.setlocale("LC_NUMERIC", "C")
  lst_GeMAPS(system.file("samples", "sustained", "a1.wav", package = "superassp"))
  expect_identical(Sys.getlocale("LC_NUMERIC"), "C")
})

test_that("openSMILE failures carry openSMILE's own message", {
  skip_on_os("windows")
  conf <- tempfile(fileext = ".conf")
  writeLines(c("[componentInstances:cComponentManager]",
               "instance[dataMemory].type=cDataMemory",
               "instance[x].type=cNoSuchComponent"), conf)
  audio <- read_audio(golden_file("mono16k_2s.wav"))
  expect_error(superassp:::opensmile_extract_cpp(audio, conf), "cNoSuchComponent")
})

test_that("openSMILE and decoding errors name the file", {
  skip_on_os("windows")
  short <- tempfile("tooshort", fileext = ".wav")
  x <- read_audio(golden_file("mono16k_2s.wav"), 0, 0.01)
  attr(x, "fileInfo") <- c(21L, 2L)
  write_ssff(x, short)
  expect_error(lst_GeMAPS(short), basename(short), fixed = TRUE)
  expect_error(lst_eGeMAPS(short), basename(short), fixed = TRUE)
  junk <- tempfile("junk", fileext = ".wav")
  writeLines("not audio", junk)
  expect_error(lst_emobase(junk), basename(junk), fixed = TRUE)
})
