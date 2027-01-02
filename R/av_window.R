#' Decode audio with av, cut to a sample-exact time window
#'
#' \\code{av::read_audio_bin()} is not sample exact when asked to start partway
#' into a file: depending on the format it starts late, returns the wrong number
#' of samples, or (mp3, mp4) samples that differ from a decode of the whole
#' file. Decoding from the beginning is exact, so this decodes up to a little
#' past \\code{end} and cuts by sample. The rule is libassp's: first sample
#' \\code{ceiling(begin * sr)}, last \\code{floor(end * sr)}, 0-based and
#' inclusive, with \\code{sr} the rate of the returned signal.
#'
#' All package code that needs a time window from \\pkg{av} must use this.
#'
#' @param file Path to the media file.
#' @param begin,end Window in seconds; 0 means start and end of file.
#' @param channels,sample_rate Passed to \\code{av::read_audio_bin()}.
#' @return As \\code{av::read_audio_bin()}: interleaved s32 samples with
#'   \\code{channels} and \\code{sample_rate} attributes. Empty if the window
#'   holds no samples.
#' @keywords internal
#' @noRd
.av_read_window <- function(file, begin = 0, end = 0, channels = NULL,
                            sample_rate = NULL) {
  # ponytail: decodes everything before the window, so late windows in long
  # files cost as much as reading up to them
  x <- av::read_audio_bin(file, channels = channels, sample_rate = sample_rate,
                          end_time = if (isTRUE(end > 0)) end + 1 else NULL)
  ch <- attr(x, "channels")
  sr <- attr(x, "sample_rate")
  n <- length(x) %/% ch

  first <- if (isTRUE(begin > 0)) ceiling(begin * sr) else 0
  last <- if (isTRUE(end > 0)) min(floor(end * sr), n - 1) else n - 1
  if (first == 0 && last == n - 1) return(x)

  keep <- if (last < first) integer(0) else (first * ch + 1):((last + 1) * ch)
  structure(x[keep], channels = ch, sample_rate = sr)
}
