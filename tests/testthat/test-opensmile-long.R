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
