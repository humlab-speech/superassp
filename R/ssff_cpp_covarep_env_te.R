#' Mel cepstrum of COVAREP's True Envelope (the MCEP features of COVAREP)
#'
#' Computes the mel-warped cepstral coefficients of the spectral envelope exactly as
#' COVAREP's feature-extraction script does (\code{COVAREP_feature_extraction.m}),
#' through the \pkg{covarepr} package; it requires covarepr. The envelope is the
#' True Envelope (\code{env_te}, an iterative cepstral smoothing that follows the
#' harmonic peaks) of the harmonic spectrum around each F0 estimate, so the
#' coefficients describe the vocal-tract envelope independently of F0.
#' Audio is read at full bit depth, channel 1, and is not resampled.
#'
#' @details
#' The chain is COVAREP's own, with COVAREP's constants:
#' \enumerate{
#'   \item polarity correction (\code{covarepr::cvp_polarity_reskew()}), the signal is
#'     multiplied by the detected polarity;
#'   \item F0 by SRH (\code{covarepr::cvp_pitch_srh()}, \code{minF}-\code{maxF}, hop
#'     \code{windowShift} ms); unvoiced frames (F0 = 0) are given F0 = 100 Hz, as in the script,
#'     so every SRH frame yields one analysis frame;
#'   \item sinusoidal analysis at the SRH times (\code{covarepr::cvp_sin_analysis()}: harmonic
#'     model, peak picking, 4096-point DFT, spectra kept);
#'   \item \code{covarepr::cvp_mcep_te()}: \code{hspec2spec}, then \code{env_te} of order
#'     \code{round(0.5 * fs / F0)} per frame, then \code{hspec2fwcep} of the conjugated
#'     envelope (mel warping at the sample rate of the file).
#' }
#' The result matches MATLAB COVAREP (R2025b) in the committed golden fixtures; see
#' \code{tests/testthat/golden/covarep}. A frame in an unvoiced stretch carries the
#' envelope of a 100 Hz harmonic model and is not a meaningful voice feature; combine with
#' \code{\link{trk_pitch_srh}} voicing if that matters. The envelope itself
#' (\code{covarepr::cvp_mcep_te()$E}) is not returned.
#'
#' @inheritParams trk_acf
#' @param minF,maxF Numeric. F0 search range of the SRH estimate in Hz. Defaults 50 and 500
#'   (COVAREP's script values).
#' @param windowShift Numeric. Frame shift (hop of the SRH F0 track) in milliseconds; sets the
#'   output frame rate (1000 / windowShift Hz). Default 10 ms.
#' @param mcep_order Integer. Order of the mel cepstrum; the track has \code{mcep_order + 1}
#'   columns (c0 ... c_order). Default 24 (COVAREP's \code{MCEP_ord}).
#' @param toFile Logical. If \code{TRUE}, write SSFF output files and return the
#'   number written invisibly. If \code{FALSE}, return an \code{AsspDataObj}.
#'   Default \code{FALSE}.
#' @param explicitExt Character. Output file extension. Default \code{"ete"}.
#'
#' @return If \code{toFile = FALSE}: an \code{AsspDataObj} with one track:
#'   \describe{
#'     \item{\code{mcep}}{REAL64, mel cepstrum of the True Envelope,
#'       n_frames x (mcep_order + 1).}
#'   }
#'   Frame rate: \code{1000 / windowShift} Hz (100 Hz at the default). The first frame
#'   is at \code{beginTime} plus the first SRH time (\code{start_time}). The object carries the
#'   sample rate of the audio file as \code{origFreq}.
#'   If \code{toFile = TRUE}: the number of files written, invisibly.
#'   A file that fails (for example a signal shorter than the SRH analysis needs, or a
#'   digitally silent one) gives a warning and \code{NULL} (\code{FALSE} when writing); the
#'   batch continues.
#'
#' @examples
#' \dontrun{
#' trk_covarep_env_te(
#'   system.file("samples", "sustained", "a1.wav", package = "superassp"),
#'   toFile = FALSE
#' )
#' }
#' @usage trk_covarep_env_te(
#'   listOfFiles,
#'   beginTime = 0,
#'   endTime = 0,
#'   minF = 50,
#'   maxF = 500,
#'   windowShift = 10,
#'   mcep_order = 24,
#'   toFile = FALSE,
#'   explicitExt = "ete",
#'   outputDirectory = NULL,
#'   verbose = TRUE
#' )
#' @param beginTime Start time for the extracted portion in seconds. Default: NULL (beginning of signal). Note: uses `beginTime`/`endTime` (seconds) matching DSP function conventions, unlike [read_audio()] which uses `begin`/`end`.
#' @param endTime The end time of the section of the sound files that should be analysed (in seconds). Use 0 for end of file.
#' @param outputDirectory The directory where the slice file should be stored. If not defiled (NULL), the sparse slice file will placed in the same folder as the media file.
#' @param verbose Logical. Show a progress bar (sequential path) or a progress-aware parallel apply (`pbapply`/`pbmcapply`, if installed).
#' @export
trk_covarep_env_te <- function(listOfFiles,
                               beginTime = 0.0,
                               endTime = 0.0,
                               minF = 50,
                               maxF = 500,
                               windowShift = 10,
                               mcep_order = 24,
                               toFile = FALSE,
                               explicitExt = "ete",
                               outputDirectory = NULL,
                               verbose = TRUE) {

  .require_covarepr("trk_covarep_env_te")
  fn <- "trk_covarep_env_te"
  pos <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
  if (!pos(minF) || !pos(maxF) || minF >= maxF) {
    cli::cli_abort("{.arg minF} must be positive and below {.arg maxF}.")
  }
  if (!pos(windowShift)) cli::cli_abort("{.arg windowShift} must be a positive number (ms).")
  if (!pos(mcep_order) || mcep_order != round(mcep_order)) {
    cli::cli_abort("{.arg mcep_order} must be a positive whole number.")
  }

  .cvp_trk_batch(
    fn, listOfFiles, beginTime, endTime, toFile, explicitExt,
    outputDirectory, verbose,
    analyse = function(w, file, begin) {
      r <- .cvp_mcep_chain(w$x, w$fs, minF, maxF, windowShift, mcep_order, fn = fn, file = file)
      out_obj <- list(mcep = r$mcep)
      attr(out_obj, "trackFormats") <- "REAL64"
      attr(out_obj, "sampleRate")   <- 1000 / windowShift
      attr(out_obj, "origFreq")     <- as.numeric(w$fs)
      attr(out_obj, "startTime")    <- as.numeric(begin) + r$first_time
      attr(out_obj, "startRecord")  <- 1L
      attr(out_obj, "endRecord")    <- nrow(r$mcep)
      attr(out_obj, "fileInfo")     <- c(20L, 2L)
      class(out_obj) <- "AsspDataObj"
      out_obj
    }
  )
}

# Internal: COVAREP_feature_extraction.m's MCEP chain with covarepr.
# polarity -> SRH (F0 0 -> 100 Hz) -> sin_analysis (harmonic, peak picking, dftlen 4096,
# spectra kept) -> cvp_mcep_te. Returns the mcep matrix (one row per SRH frame),
# the TE orders and the time (s) of the first frame.
.cvp_mcep_chain <- function(x, fs, minF, maxF, windowShift, mcep_order, fn, file = "") {
  pol <- .cvp_call(covarepr::cvp_polarity_reskew(x, fs), fn = fn, file = file, fs = fs)
  if (!isTRUE(pol %in% c(-1, 1))) {
    cli::cli_warn("{.fn {fn}}: no polarity decision for {.file {basename(file)}}; assuming 1.")
    pol <- 1
  }
  x <- pol * x
  srh <- .cvp_call(covarepr::cvp_pitch_srh(x, fs, minF, maxF, windowShift),
                   fn = fn, file = file, fs = fs)
  f0 <- as.numeric(srh$F0s); tt <- as.numeric(srh$time)
  if (length(f0) == 0L) cli::cli_abort("SRH returned no frames.")
  f0[f0 == 0] <- 100
  sa <- .cvp_call(
    covarepr::cvp_sin_analysis(x, fs, cbind(tt, f0),
                               list(fharmonic = TRUE, use_ls = FALSE, dftlen = 4096, frames_keepspec = TRUE)),
    fn = fn, file = file, fs = fs)
  if (length(sa$frames) == 0L) cli::cli_abort("sinusoidal analysis returned no frames.")
  m <- .cvp_call(covarepr::cvp_mcep_te(sa$frames, fs, mcep_order), fn = fn, file = file, fs = fs)
  list(mcep = unname(as.matrix(m$mcep)), te_order = m$te_order, first_time = tt[1L])
}

# Set function attributes
attr(trk_covarep_env_te, "ext") <- "ete"
attr(trk_covarep_env_te, "tracks") <- "mcep"
attr(trk_covarep_env_te, "outputType") <- "SSFF"
attr(trk_covarep_env_te, "nativeFiletypes") <- character()
