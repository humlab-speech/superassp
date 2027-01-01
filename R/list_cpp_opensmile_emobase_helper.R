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
  audio <- .emobase_window(file, beginTime, endTime)
  result <- opensmile_emobase_cpp(audio$samples, audio$channels,
                                  audio$sample_rate, config_file, verbose)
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
  # ponytail: whole-file decode, memory grows with file length, not window length
  invisible(utils::capture.output(x <- av::read_audio_bin(file), type = "message"))
  channels <- attr(x, "channels")
  sample_rate <- attr(x, "sample_rate")
  n <- length(x) %/% channels

  first <- max(ceiling(beginTime * sample_rate), 0)
  last <- if (endTime > 0) min(floor(endTime * sample_rate), n - 1) else n - 1
  if (last < first) {
    cli::cli_abort("Empty time window ({beginTime} to {endTime} s) in {.file {basename(file)}}.")
  }
  if (first > 0 || last < n - 1) {
    x <- x[(first * channels + 1):((last + 1) * channels)]
  }
  list(samples = as.integer(x), channels = as.integer(channels),
       sample_rate = as.integer(sample_rate))
}
