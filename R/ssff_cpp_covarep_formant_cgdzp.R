#' Track formants using Chirp Group Delay Zero-Phase (CGDZP) analysis
#'
#' Estimates formant frequencies from the chirp group delay of a zero-phase
#' processed spectrum with exponential envelope warping. The computation is done
#' by the \pkg{covarepr} package (a port of MATLAB COVAREP's \code{formant_CGDZP});
#' it requires covarepr. Audio is read at full bit depth, channel 1.
#' Works well on nasals and fricative transitions where LPC-based trackers
#' (e.g., \code{trk_formant_burg()}) struggle because it avoids all-pole model
#' assumptions.
#'
#' @inheritParams trk_acf
#' @param frameSize Numeric. Analysis window length in milliseconds. Default 30 ms.
#' @param frameShift Numeric. Frame shift in milliseconds; sets output frame rate
#'   (1000 / frameShift Hz). Default 10 ms.
#' @param toFile Logical. If \code{TRUE}, write SSFF output files and return the
#'   number written invisibly. If \code{FALSE}, return an \code{AsspDataObj}.
#'   Default \code{FALSE}.
#' @param explicitExt Character. Output file extension. Default \code{"cgf"}.
#'
#' @return If \code{toFile = FALSE}: an \code{AsspDataObj} with tracks:
#'   \describe{
#'     \item{\code{F1}}{INT16, first formant frequency in Hz, n_frames × 1.
#'       Zero for unreliable or unvoiced frames.}
#'     \item{\code{F2}}{INT16, second formant frequency in Hz, n_frames × 1.}
#'     \item{\code{F3}}{INT16, third formant frequency in Hz, n_frames × 1.}
#'     \item{\code{F4}}{INT16, fourth formant frequency in Hz, n_frames × 1.}
#'     \item{\code{F5}}{INT16, fifth formant frequency in Hz, n_frames × 1.}
#'   }
#'   Frame rate: \code{1 / frameShift} (100 Hz by default). The first frame is at
#'   \code{beginTime} plus the centre of the first analysis window (covarepr's
#'   \code{t_analysis[1]}, 15 ms for a 30 ms window), so \code{start_time} carries
#'   that offset. The object also carries \code{origFreq}, the sample rate of the audio file.
#'   If \code{toFile = TRUE}: the number of files written, invisibly.
#'   A file that fails (unreadable, shorter than one analysis frame) gives a warning
#'   and \code{NULL} (\code{FALSE} when writing); the batch continues.
#'
#' @details
#' Zeros are kept as zeros (they are not mapped to \code{NA}), as before the move to covarepr.
#' Temporal continuity is enforced with a 250 Hz maximum frame-to-frame jump
#' threshold. The exponential envelope warping factor is adjusted automatically
#' to yield exactly five formant candidates per frame. Frames with fewer than
#' five reliable peaks are filled from adjacent frames; remaining zeros indicate
#' no reliable estimate.
#'
#' @examples
#' \dontrun{
#' # Single file, return object
#' formants <- trk_formant_cgdzp("speech.wav", toFile = FALSE)
#'
#' # Batch process multiple files
#' files <- c("file1.wav", "file2.wav")
#' trk_formant_cgdzp(files, toFile = TRUE, outputDirectory = "output/")
#'
#' # Custom frame parameters
#' formants <- trk_formant_cgdzp("speech.wav",
#'                              frameSize = 40,
#'                              frameShift = 5,
#'                              toFile = FALSE)
#' }
#'
#' @usage trk_formant_cgdzp(
#'   listOfFiles,
#'   beginTime = 0,
#'   endTime = 0,
#'   frameSize = 30,
#'   frameShift = 10,
#'   toFile = FALSE,
#'   explicitExt = "cgf",
#'   outputDirectory = NULL,
#'   verbose = TRUE
#' )
#' @param beginTime Start time for the extracted portion in seconds. Default: NULL (beginning of signal). Note: uses `beginTime`/`endTime` (seconds) matching DSP function conventions, unlike [read_audio()] which uses `begin`/`end`.
#' @param endTime The end time of the section of the sound files that should be analysed (in seconds). Use 0 for end of file.
#' @param outputDirectory The directory where the slice file should be stored. If not defiled (NULL), the sparse slice file will placed in the same folder as the media file.
#' @param verbose Logical. Show a progress bar (sequential path) or a progress-aware parallel apply (`pbapply`/`pbmcapply`, if installed).
#' @export
trk_formant_cgdzp <- function(listOfFiles,
                             beginTime = 0.0,
                             endTime = 0.0,
                             frameSize = 30,
                             frameShift = 10,
                             toFile = FALSE,
                             explicitExt = "cgf",
                             outputDirectory = NULL,
                             verbose = TRUE) {

  .require_covarepr("trk_formant_cgdzp")
  fn <- "trk_formant_cgdzp"
  if (!is.numeric(frameSize) || length(frameSize) != 1L || !is.finite(frameSize) || frameSize <= 0) {
    cli::cli_abort("{.arg frameSize} must be a single positive number (ms).")
  }
  if (!is.numeric(frameShift) || length(frameShift) != 1L || !is.finite(frameShift) || frameShift <= 0) {
    cli::cli_abort("{.arg frameShift} must be a single positive number (ms).")
  }

  .cvp_trk_batch(
    fn, listOfFiles, beginTime, endTime, toFile, explicitExt,
    outputDirectory, verbose,
    analyse = function(w, file, begin) {
      r <- .cvp_call(covarepr::cvp_formant_cgdzp(w$x, w$fs, frameSize, frameShift),
                     fn = fn, file = file, fs = w$fs)
      n <- length(r$t_analysis)
      if (n == 0L) {
        cli::cli_abort("the signal is shorter than one analysis frame ({frameSize} ms).")
      }
      fp <- matrix(as.numeric(r$formantPeaks), nrow = n)
      out_obj <- stats::setNames(lapply(1:5, function(k) fp[, k, drop = FALSE]),
                                 paste0("F", 1:5))
      attr(out_obj, "trackFormats") <- rep("INT16", 5L)
      attr(out_obj, "sampleRate")   <- if (n > 1L) 1 / stats::median(diff(r$t_analysis)) else 1000 / frameShift
      attr(out_obj, "origFreq")     <- as.numeric(w$fs)
      attr(out_obj, "startTime")    <- as.numeric(begin) + as.numeric(r$t_analysis[1L])
      attr(out_obj, "startRecord")  <- 1L
      attr(out_obj, "endRecord")    <- n
      attr(out_obj, "fileInfo")     <- c(20L, 2L)
      class(out_obj) <- "AsspDataObj"
      out_obj
    }
  )
}

# Set function attributes
attr(trk_formant_cgdzp, "ext") <- "cgf"
attr(trk_formant_cgdzp, "tracks") <- c("F1", "F2", "F3", "F4", "F5")
attr(trk_formant_cgdzp, "outputType") <- "SSFF"
attr(trk_formant_cgdzp, "nativeFiletypes") <- character()
