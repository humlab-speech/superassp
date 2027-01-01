sample_file <- function(f) {
  system.file("samples", "sustained", f, package = "superassp", mustWork = TRUE)
}
formats <- c("a1.wav", "a2.flac", "a4.aiff", "a64b.wav", "a7.mp3", "a8.ogg", "a1.mp4")

# 1-2 s at rate sr under the package's window rule, as rows of the full decode
rows <- function(sr) (ceiling(1 * sr) + 1):(floor(2 * sr) + 1)

test_that("read_audio windows are sample-exact in every format", {
  for (f in formats) {
    full <- suppressWarnings(read_audio(sample_file(f)))
    win <- suppressWarnings(read_audio(sample_file(f), 1, 2))
    expect_identical(unname(win$audio[, 1]),
                     unname(full$audio[rows(attr(full, "sampleRate")), 1]), info = f)
  }
})

test_that("resampled windows are cut from the resampled signal", {
  for (f in c("a1.wav", "a2.flac", "a8.ogg")) {
    load <- function(...) superassp:::av_to_asspDataObj(sample_file(f), ..., target_sample_rate = 16000)
    expect_identical(unname(load(1, 2)$audio[, 1]), unname(load()$audio[rows(16000), 1]), info = f)
  }
})

test_that("wrappers that decode with av give the same window for WAV and FLAC", {
  for (fn in c("trk_pitch_vat", "trk_iaif_vat", "trk_creak_vat", "lst_vq_vat",
               "trk_formant_tvwlp", "trk_gfmiaif")) {
    run <- function(f) {
      out <- suppressWarnings(get(fn)(sample_file(f), beginTime = 1, endTime = 2,
                                      toFile = FALSE, verbose = FALSE))
      # the source file's name and format are recorded on the result
      if (inherits(out, "AsspDataObj")) return(lapply(out, unname))
      out$meta$file <- NULL
      out
    }
    wav <- run("a1.wav")
    expect_false(is.null(wav), info = fn)
    expect_equal(run("a2.flac"), wav, info = fn)
  }
})

test_that("only .av_read_window() passes a time window to av", {
  ns <- asNamespace("superassp")
  seeks <- function(e) {
    if (is.call(e) && grepl("read_audio_bin", deparse(e[[1]])[1]) &&
        any(c("start_time", "end_time") %in% names(e))) return(TRUE)
    is.recursive(e) && any(vapply(as.list(e), seeks, logical(1)))
  }
  bad <- Filter(function(n) {
    f <- get(n, ns)
    is.function(f) && !is.primitive(f) && n != ".av_read_window" && seeks(body(f))
  }, ls(ns, all.names = TRUE))
  expect_identical(bad, character(0))
})
