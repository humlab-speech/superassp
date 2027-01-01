#' Compute emobase Features (C++ Implementation)
#'
#' Runs the openSMILE emobase configuration through libopensmile on audio
#' decoded with \pkg{av}, at the file's own sampling rate.
#'
#' @param file Path to audio file
#' @param beginTime Start time in seconds (default: 0)
#' @param endTime End time in seconds (default: 0 = end of file)
#' @param verbose Print processing information (default: FALSE)
#' @return Named list with 988 emobase features
#' @keywords internal
lst_emobase_cpp <- function(file, beginTime = 0, endTime = 0, verbose = FALSE) {

  config_file <- system.file("opensmile", "config", "emobase",
                             "emobase_external.conf", package = "superassp")
  if (!nzchar(config_file)) {
    cli::cli_abort("emobase config file not found")
  }

  .warn_if_lossy_input(file)
  # the window check keeps its own message; only decoding and openSMILE failures
  # are re-raised
  .check_window(beginTime, endTime)
  result <- .smile_call({
    audio <- .emobase_window(file, beginTime, endTime)
    float_input <- startsWith(media_info(file)$audio$codec, "pcm_f")
    opensmile_emobase_cpp(audio$samples, audio$channels, audio$sample_rate,
                          float_input, config_file, verbose)
  }, file)
  if (length(result) == 0) {
    cli::cli_abort("{.file {basename(file)}}: the signal is too short for emobase (at least 40 ms is needed).")
  }
  result
}

#' Decode a file with av and cut a sample-exact time window
#'
#' The whole file is decoded and then sliced, because the \code{start_time} and
#' \code{end_time} of \code{av::read_audio_bin()} are not sample exact. The
#' window rule is libassp's: first sample \code{ceiling(beginTime * sr)}, last
#' \code{floor(endTime * sr)}, 0-based and inclusive.
#'
#' @return List with \code{samples} (interleaved s32), \code{channels} and
#'   \code{sample_rate}.
#' @keywords internal
#' @noRd
.emobase_window <- function(file, beginTime = 0, endTime = 0) {
  .check_window(beginTime, endTime)
  # ponytail: whole-file decode and one openSMILE buffer for the whole signal;
  # memory grows with file length (about 4.5x SMILExtract's). Chunked feeding
  # would need smile_run() on a worker thread.
  invisible(utils::capture.output(x <- av::read_audio_bin(file), type = "message"))
  channels <- attr(x, "channels")
  sample_rate <- attr(x, "sample_rate")
  n <- length(x) %/% channels

  first <- ceiling(beginTime * sample_rate)
  last <- if (endTime > 0) min(floor(endTime * sample_rate), n - 1) else n - 1
  if (last < first) {
    cli::cli_abort("Empty time window ({beginTime} to {endTime} s) in {.file {basename(file)}}.")
  }
  if (first > 0 || last < n - 1) {
    x <- x[(first * channels + 1):((last + 1) * channels)]
  }
  attributes(x) <- NULL  # in place of a copy through as.integer()
  list(samples = x, channels = as.integer(channels),
       sample_rate = as.integer(sample_rate))
}

#' @keywords internal
#' @noRd
.check_window <- function(beginTime, endTime) {
  ok <- function(t) is.numeric(t) && length(t) == 1 && is.finite(t) && t >= 0
  if (!ok(beginTime) || !ok(endTime) || (endTime > 0 && endTime <= beginTime)) {
    cli::cli_abort(c("Invalid time window ({beginTime} to {endTime} s).",
                     "i" = "Give single non-negative times with {.arg endTime} after {.arg beginTime}, or 0 for the end of the file."))
  }
}
