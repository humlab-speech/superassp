#' Track spectral tilt using D'Alessandro PeakSlope (Morlet wavelet)
#'
#' Returns a per-frame spectral tilt estimate related to breathiness and voice
#' quality \insertCite{kane2011peakslope}{superassp}. Captures similar information to
#' CPP and H1-H2 but via multi-scale wavelet analysis.
#'
#' @details
#' Spectral tilt is estimated by fitting a linear slope across peak magnitudes
#' at seven Morlet wavelet scales. Lower (more negative) values indicate a steeper
#' spectral slope, associated with creakier phonation; higher values indicate
#' breathier or modal phonation.
#'
#' @inheritParams trk_acf
#' @param toFile Logical. If \code{TRUE}, write SSFF output files and return the
#'   number written invisibly. If \code{FALSE}, return an \code{AsspDataObj}.
#'   Default \code{FALSE}.
#' @param explicitExt Character. Output file extension. Default \code{"psl"}.
#'
#' @return If \code{toFile = FALSE}: an \code{AsspDataObj} with track:
#'   \describe{
#'     \item{\code{peakslope}}{REAL32, spectral tilt slope (log10(magnitude) per scale
#'       unit), n_frames × 1. Negative = energy at low scales (bright/tense voice);
#'       positive = energy at high scales (breathy/relaxed voice).}
#'   }
#'   Frame rate: 100 Hz (10 ms hop; 40 ms analysis window); at sampling rates where
#'   10 ms is not a whole number of samples (e.g. 22.05 kHz) the hop is
#'   \code{round(0.01 * fs)} samples and the rate is \code{fs} divided by that. The first frame is
#'   centred 0.02 s into the analysed window, so \code{start_time = beginTime + 0.02}.
#'   If \code{toFile = TRUE}: the number of files written, returned invisibly.
#'
#' @details
#' The computation is done by the \pkg{covarepr} package (a port of MATLAB
#' COVAREP's \code{peakSlope}); it requires covarepr. Audio is read at full bit
#' depth, channel 1, and is not resampled. The wrapper does \emph{not} correct
#' signal polarity (the measure uses wavelet magnitudes and does not depend on
#' it). A silent frame gives a slope of 0. A file shorter than one 40 ms frame,
#' or one that cannot be read, gives a warning and \code{NULL} in its slot;
#' other files still run.
#'
#' Seven D'Alessandro Morlet wavelets at octave-spaced scales (2^0 to 2^6) are
#' convolved with the signal. The maximum magnitude in each 40 ms frame is taken per
#' scale, log10-transformed, and a linear regression slope is computed across the
#' seven scale-magnitude pairs.
#'
#' @examples
#' \dontrun{
#' # Single file, return object
#' peakslope <- trk_peakslope("speech.wav", toFile = FALSE)
#'
#' # Batch process multiple files
#' files <- c("file1.wav", "file2.wav")
#' trk_peakslope(files, toFile = TRUE, outputDirectory = "output/")
#' }
#'
#' @references \insertAllCited{}
#' @usage trk_peakslope(
#'   listOfFiles,
#'   beginTime = 0,
#'   endTime = 0,
#'   toFile = FALSE,
#'   explicitExt = "psl",
#'   outputDirectory = NULL,
#'   verbose = TRUE
#' )
#' @param beginTime Start time for the extracted portion in seconds. Default: NULL (beginning of signal). Note: uses `beginTime`/`endTime` (seconds) matching DSP function conventions, unlike [read_audio()] which uses `begin`/`end`.
#' @param endTime The end time of the section of the sound files that should be analysed (in seconds). Use 0 for end of file.
#' @param outputDirectory The directory where the slice file should be stored. If not defiled (NULL), the sparse slice file will placed in the same folder as the media file.
#' @param verbose Logical. Show a progress bar (sequential path) or a progress-aware parallel apply (`pbapply`/`pbmcapply`, if installed).
#' @export
trk_peakslope <- function(listOfFiles,
                          beginTime = 0.0,
                          endTime = 0.0,
                          toFile = FALSE,
                          explicitExt = "psl",
                          outputDirectory = NULL,
                          verbose = TRUE) {

  .require_covarepr("trk_peakslope")

  .cvp_trk_batch(
    "trk_peakslope", listOfFiles, beginTime, endTime, toFile, explicitExt,
    outputDirectory, verbose,
    analyse = function(w, file, begin) {
      ps <- .cvp_call(covarepr::cvp_peakslope(w$x, w$fs),
                      fn = "trk_peakslope", file = file, fs = w$fs)
      if (nrow(ps) == 0L) {
        cli::cli_abort("signal shorter than one 40 ms frame; no peakslope frames.")
      }
      # frames are a whole number of samples apart (round(10 ms * fs)): the rate is the one
      # implied by covarepr's frame times (100 Hz unless 10 ms is not a whole number of samples)
      rate <- if (nrow(ps) > 1L) 1 / stats::median(diff(ps[, "time"])) else 100
      out_obj <- list(peakslope = matrix(as.numeric(ps[, "slope"]), ncol = 1L))
      attr(out_obj, "trackFormats") <- "REAL32"
      attr(out_obj, "sampleRate")   <- rate
      attr(out_obj, "origFreq")     <- as.numeric(w$fs)
      attr(out_obj, "startTime")    <- as.numeric(begin) + as.numeric(ps[1L, "time"])
      attr(out_obj, "startRecord")  <- 1L
      attr(out_obj, "endRecord")    <- as.integer(nrow(ps))
      attr(out_obj, "fileInfo")     <- c(20L, 2L)
      class(out_obj) <- "AsspDataObj"
      out_obj
    }
  )
}

# Set function attributes
attr(trk_peakslope, "ext") <- "psl"
attr(trk_peakslope, "tracks") <- c("peakslope")
attr(trk_peakslope, "outputType") <- "SSFF"
attr(trk_peakslope, "nativeFiletypes") <- character()
