#' Detect voiced frames using Drugman's multi-branch VAD
#'
#' Estimates per-frame speech activity as posterior probabilities using three
#' independent ANN classifiers (MFCC-based, Sadjadi pitch-related, and CPP/SRH
#' features) combined by geometric mean \insertCite{Drugman2016VAD}{superassp}.
#' Suitable for pre-filtering frames before pitch or voice quality analysis.
#' The computation is done by the \pkg{covarepr} package (a port of MATLAB
#' COVAREP's \code{VAD_Drugman}); it requires covarepr. Audio is read at full bit
#' depth, channel 1.
#'
#' @inheritParams trk_acf
#' @param toFile Logical. If \code{TRUE}, write SSFF output files and return the
#'   number written invisibly. If \code{FALSE}, return an \code{AsspDataObj}.
#'   Default \code{FALSE}.
#' @param explicitExt Character. Output file extension. Default \code{"cvd"}.
#'
#' @return If \code{toFile = FALSE}: an \code{AsspDataObj} with tracks:
#'   \describe{
#'     \item{\code{vad_final}}{REAL64, ensemble voicing posterior (geometric mean of
#'       three branches), 0-1, n_frames x 1. Recommended for downstream use.}
#'     \item{\code{vad_mfcc}}{REAL64, MFCC-branch posterior, 0-1, n_frames x 1.}
#'     \item{\code{vad_sadjadi}}{REAL64, Sadjadi pitch-feature posterior, 0-1, n_frames x 1.}
#'     \item{\code{vad_new}}{REAL64, CPP/SRH-feature posterior, 0-1, n_frames x 1.}
#'   }
#'   Frame rate: 100 Hz (10 ms hop, covarepr's own frame grid; the frames are not
#'   interpolated). The first frame is at \code{beginTime + t[1]} (about 0.015 s: the
#'   centre of the first 30 ms window), so \code{start_time} carries that offset.
#'   The object also carries \code{origFreq}, the sample rate of the audio file.
#'   If \code{toFile = TRUE}: the number of files written, invisibly.
#'   A file that fails (unreadable, shorter than about 0.1 s, digitally silent)
#'   gives a warning and \code{NULL} (\code{FALSE} when writing); the batch continues.
#'
#' @details
#' covarepr resamples to 16 kHz internally (no resampling is done here), and the
#' wrapper passes the signal to it at full amplitude (no normalisation). A threshold
#' of 0.5 on \code{vad_final} gives a reasonable binary voiced/unvoiced decision; 0.7
#' is more conservative. The ANN weights are those of COVAREP, bundled in covarepr.
#' Signals shorter than a few hundred samples (below one 30 ms frame, or too short
#' for the CPP feature) make covarepr error, so the file is skipped with a warning.
#' A digitally silent signal gives \code{NaN} posteriors in covarepr (as in MATLAB);
#' the file is then skipped with a warning.
#'
#' @references \insertAllCited{}
#' @examples
#' \dontrun{
#' trk_covarep_vad_drugman(
#'   system.file("samples", "sustained", "a1.wav", package = "superassp"),
#'   toFile = FALSE
#' )
#' }
#' @usage trk_covarep_vad_drugman(
#'   listOfFiles,
#'   beginTime = 0,
#'   endTime = 0,
#'   toFile = FALSE,
#'   explicitExt = "cvd",
#'   outputDirectory = NULL,
#'   verbose = TRUE
#' )
#' @param beginTime Start time for the extracted portion in seconds. Default: NULL (beginning of signal). Note: uses `beginTime`/`endTime` (seconds) matching DSP function conventions, unlike [read_audio()] which uses `begin`/`end`.
#' @param endTime The end time of the section of the sound files that should be analysed (in seconds). Use 0 for end of file.
#' @param outputDirectory The directory where the slice file should be stored. If not defiled (NULL), the sparse slice file will placed in the same folder as the media file.
#' @param verbose Logical. Show a progress bar (sequential path) or a progress-aware parallel apply (`pbapply`/`pbmcapply`, if installed).
#' @export
trk_covarep_vad_drugman <- function(listOfFiles,
                                    beginTime = 0.0,
                                    endTime = 0.0,
                                    toFile = FALSE,
                                    explicitExt = "cvd",
                                    outputDirectory = NULL,
                                    verbose = TRUE) {

  .require_covarepr("trk_covarep_vad_drugman")
  fn <- "trk_covarep_vad_drugman"

  .cvp_trk_batch(
    fn, listOfFiles, beginTime, endTime, toFile, explicitExt,
    outputDirectory, verbose,
    analyse = function(w, file, begin) {
      r <- .cvp_call(covarepr::cvp_vad_drugman(w$x, w$fs), fn = fn, file = file, fs = w$fs)
      if (length(r$t) == 0L || all(is.nan(r$Outs_Final))) {
        cli::cli_abort("no speech-activity frames (the signal is digitally silent or too short).")
      }
      col <- function(v) matrix(as.numeric(v), ncol = 1L)
      out_obj <- list(
        vad_final   = col(r$Outs_Final),
        vad_mfcc    = col(r$Outs_MFCC),
        vad_sadjadi = col(r$Outs_Sadjadi),
        vad_new     = col(r$Outs_New)
      )
      attr(out_obj, "trackFormats") <- rep("REAL64", 4L)
      attr(out_obj, "sampleRate")   <- if (length(r$t) > 1L) 1 / stats::median(diff(r$t)) else 100
      attr(out_obj, "origFreq")     <- as.numeric(w$fs)
      attr(out_obj, "startTime")    <- as.numeric(begin) + as.numeric(r$t[1L])
      attr(out_obj, "startRecord")  <- 1L
      attr(out_obj, "endRecord")    <- length(r$t)
      attr(out_obj, "fileInfo")     <- c(20L, 2L)
      class(out_obj) <- "AsspDataObj"
      out_obj
    }
  )
}

# Set function attributes
attr(trk_covarep_vad_drugman, "ext") <- "cvd"
attr(trk_covarep_vad_drugman, "tracks") <- c("vad_final", "vad_mfcc", "vad_sadjadi", "vad_new")
attr(trk_covarep_vad_drugman, "outputType") <- "SSFF"
attr(trk_covarep_vad_drugman, "nativeFiletypes") <- character()
