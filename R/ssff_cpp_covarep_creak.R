#' Detect creaky voice (vocal fry) per 10 ms frame
#'
#' Estimates the probability of creaky phonation every 10 ms with the neural
#' network of Drugman, Kane and Gobl \insertCite{Kane2013Creak}{superassp},
#' and a binary decision. Prefer this over HNR-based measures when
#' distinguishing creak from breathiness. The computation is done by the
#' \pkg{covarepr} package (a port of MATLAB COVAREP's \code{detect_creaky_voice});
#' it requires covarepr. Audio is read at full bit depth, channel 1, and is not
#' resampled. The wrapper does \emph{not} correct signal polarity (MATLAB
#' COVAREP's pipeline runs the detector on \code{polarity * x}; use
#' \code{\link{lst_polarity}} first and invert the input if it returns -1).
#'
#' @inheritParams trk_acf
#' @param toFile Logical. If \code{TRUE}, write SSFF output files and return the
#'   number written invisibly. If \code{FALSE}, return an \code{AsspDataObj}.
#'   Default \code{FALSE}.
#' @param explicitExt Character. Output file extension. Default \code{"crk"}.
#' @param segment Logical. Analyse signals of 10000 samples or more in
#'   non-overlapping pieces below 10000 samples (default \code{TRUE}); see
#'   Details. \code{FALSE} analyses the signal in one call, as MATLAB does, and
#'   gives a warning for signals of 10000 samples or more.
#'
#' @return If \code{toFile = FALSE}: an \code{AsspDataObj} with tracks:
#'   \describe{
#'     \item{\code{creak_pp}}{REAL64, creak probability (network output), 0-1,
#'       n_frames x 1. Values above 0.5 indicate creak.}
#'     \item{\code{creak_bin}}{REAL64, creak decision (0 = non-creaky, 1 =
#'       creaky): the probability, median-filtered over 3 frames, above 0.3.}
#'   }
#'   Frame rate: 100 Hz. Frame \code{i} is at sample number
#'   \code{round(i * 0.01 * fs)} (1-based, the \emph{end} of the \code{i}-th
#'   10 ms of the window), so \code{start_time = beginTime + sample[1] / fs}
#'   (0.01 s at the first frame). The returned object carries the 100 Hz rate
#'   nominally; at rates where 10 ms is not a whole number of samples (e.g.
#'   22.05 kHz) the true spacing alternates by one sample.
#'   If \code{toFile = TRUE}: the number of files written, returned invisibly.
#'   A file that fails (unreadable, shorter than two 10 ms frames, ...) gives a
#'   warning and \code{NULL} in its slot; other files still run.
#'
#' @details
#' \strong{Deliberate deviation from COVAREP for long signals.} The detector's
#' band-pass is applied with \code{filtfilt}. MATLAB's \code{filtfilt} changes
#' algorithm at 10000 samples and covarepr's \code{filtfilt} agrees with MATLAB's
#' only below that length. With \code{segment = TRUE} a signal of 10000 samples or more is
#' cut into equal, non-overlapping pieces below 10000 samples, each a whole
#' number of 10 ms hops (the last also holds the sub-hop remainder), so that the
#' per-piece frame grids join into one 10 ms grid. Each piece is analysed
#' separately and the sample numbers are offset by the piece start. Every piece
#' is therefore exactly COVAREP's result on that piece, but the band-pass
#' filter restarts at each boundary, so frames near the boundaries differ from
#' COVAREP's single call on the whole signal. Measured on the 4 s test
#' vowel \code{a1}, the segmented default disagrees with MATLAB's single call on
#' 21.6 \% of the binary decisions (largest probability error 0.757), while
#' \code{segment = FALSE} reproduced all decisions with a probability error of
#' about 1.3e-10. \code{segment = FALSE} makes the single call, as MATLAB does,
#' and warns for signals of 10000 samples or more, because covarepr's
#' \code{filtfilt} parity with MATLAB is established only below that length; it
#' held on that file but is not guaranteed on every signal. Signals below 10000
#' samples are not affected by \code{segment}.
#'
#' Silent-input behaviour applies per piece: a digitally silent (all-zero) piece
#' gives \code{creak_pp = creak_bin = 0} on its frames and one warning naming
#' the pieces' start times; only if every piece is silent is the file skipped
#' (warning and \code{NULL}), as for a silent signal below 10000 samples.
#'
#' The detector's band-pass is unstable from 22.05 kHz (also in MATLAB): input at
#' 22.05 kHz or above gives a warning (once per file). covarepr may then error
#' (for example \dQuote{power contour is all zero or infinite} at 32 kHz, or
#' \dQuote{frame and window lengths differ} at 22.05 kHz on noise); the file is
#' then skipped with a warning and \code{NULL}, not returned with degraded
#' values. Resample to 16 kHz or lower first. Any other covarepr error on a
#' piece of a segmented signal likewise skips the whole file. Rates without a
#' tabulated filter design (anything but 8, 11.025, 16, 22.05, 32, 44.1, 48 and
#' 96 kHz) give a warning that parity with COVAREP is not established.
#'
#' @references \insertAllCited{}
#' @examples
#' \dontrun{
#' trk_covarep_creak(
#'   system.file("samples", "sustained", "a1.wav", package = "superassp"),
#'   toFile = FALSE
#' )
#' }
#' @usage trk_covarep_creak(
#'   listOfFiles,
#'   beginTime = 0,
#'   endTime = 0,
#'   toFile = FALSE,
#'   explicitExt = "crk",
#'   outputDirectory = NULL,
#'   verbose = TRUE,
#'   segment = TRUE
#' )
#' @param beginTime Start time for the extracted portion in seconds. Default: NULL (beginning of signal). Note: uses `beginTime`/`endTime` (seconds) matching DSP function conventions, unlike [read_audio()] which uses `begin`/`end`.
#' @param endTime The end time of the section of the sound files that should be analysed (in seconds). Use 0 for end of file.
#' @param outputDirectory The directory where the slice file should be stored. If not defiled (NULL), the sparse slice file will placed in the same folder as the media file.
#' @param verbose Logical. Show a progress bar (sequential path) or a progress-aware parallel apply (`pbapply`/`pbmcapply`, if installed).
#' @export
trk_covarep_creak <- function(listOfFiles,
                              beginTime = 0.0,
                              endTime = 0.0,
                              toFile = FALSE,
                              explicitExt = "crk",
                              outputDirectory = NULL,
                              verbose = TRUE,
                              segment = TRUE) {

  .require_covarepr("trk_covarep_creak")
  if (!is.logical(segment) || length(segment) != 1L || is.na(segment)) {
    cli::cli_abort("{.arg segment} must be TRUE or FALSE.")
  }
  fn <- "trk_covarep_creak"

  .cvp_trk_batch(
    fn, listOfFiles, beginTime, endTime, toFile, explicitExt,
    outputDirectory, verbose,
    analyse = function(w, file, begin) {
      n <- length(w$x)
      if (w$fs >= 22050) {
        cli::cli_warn(
          c("{.fn {fn}}: the creak band-pass filter is unstable at {w$fs} Hz.",
            "i" = "covarepr may error at 22.05 kHz and above, which skips the file. Resample to 16 kHz or lower."),
          .frequency = "once",
          .frequency_id = paste0("superassp_cvp_creak_rate_", normalizePath(file, mustWork = FALSE))
        )
      }
      detect <- function(x, fs) {
        .cvp_call(covarepr::cvp_detect_creaky_voice(x, fs), fn = fn, file = file, fs = fs)
      }
      if (n >= 10000L && segment) {
        r <- .cvp_creak_segmented(w$x, w$fs, detect)
        ss <- attr(r, "silent_start")
        if (length(ss)) {
          cli::cli_warn(c(
            "{.fn {fn}}: {length(ss)} digitally silent piece{?s} in {.file {basename(file)}}; creak_pp and creak_bin are 0 there.",
            "i" = "Piece start time{?s} (s, from the window start): {round(ss + begin, 3)}."))
        }
      } else {
        if (n >= 10000L) {
          cli::cli_warn(c(
            "{.fn {fn}}: {.file {basename(file)}} has {n} samples and {.code segment = FALSE}.",
            "i" = "covarepr's filtfilt agrees with MATLAB's only below 10000 samples, so the single call is not guaranteed to match COVAREP (it did on the 4 s test file); the segmented default differs from it on 21.6 % of decisions there."
          ))
        }
        r <- detect(w$x, w$fs)
      }
      if (nrow(r$creak_pp) == 0L) cli::cli_abort("no creak frames.")
      out_obj <- list(
        creak_pp  = matrix(as.numeric(r$creak_pp[, 1L]), ncol = 1L),
        creak_bin = matrix(as.numeric(r$creak_bin[, 1L]), ncol = 1L)
      )
      attr(out_obj, "trackFormats") <- rep("REAL64", 2L)
      attr(out_obj, "sampleRate")   <- 100
      attr(out_obj, "origFreq")     <- as.numeric(w$fs)
      attr(out_obj, "startTime")    <- as.numeric(begin) + as.numeric(r$creak_pp[1L, 2L]) / w$fs
      attr(out_obj, "startRecord")  <- 1L
      attr(out_obj, "endRecord")    <- as.integer(nrow(r$creak_pp))
      attr(out_obj, "fileInfo")     <- c(20L, 2L)
      class(out_obj) <- "AsspDataObj"
      out_obj
    }
  )
}

# Set function attributes
attr(trk_covarep_creak, "ext") <- "crk"
attr(trk_covarep_creak, "tracks") <- c("creak_pp", "creak_bin")
attr(trk_covarep_creak, "outputType") <- "SSFF"
attr(trk_covarep_creak, "nativeFiletypes") <- character()
