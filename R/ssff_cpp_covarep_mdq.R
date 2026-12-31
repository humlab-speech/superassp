#' Maxima Dispersion Quotient (MDQ) through covarepr
#'
#' Computes the Maxima Dispersion Quotient of Kane and Gobl (2013), a measure of how
#' impulse-like the glottal excitation is (higher values: more dispersed wavelet maxima,
#' breathier voice), with COVAREP's \code{mdq} through the \pkg{covarepr} package; it
#' requires covarepr. The per-GCI values are resampled to a 100 Hz grid so the track can
#' sit alongside other \code{trk_*} tracks. Audio is read at full bit depth, channel 1, and
#' is not resampled or normalised.
#'
#' @details
#' The chain is the one MATLAB Voice Analysis Toolkit uses; given the same GCIs it is
#' exact against the MATLAB toolkit on the Toolkit's test recording:
#' \enumerate{
#'   \item GCIs as in \code{\link{trk_covarep_gci_se_vq}} (F0mean from SRH,
#'     \code{covarepr::cvp_se_vq()}).
#'   \item LP residual \code{covarepr::cvp_lpcresidual(x, round(0.025 fs), round(0.005 fs),
#'     round(fs / 1000) + 2)}, the one SE-VQ uses.
#'   \item \code{covarepr::cvp_mdq(res, fs, (gci - 1) / fs)}, one MDQ value per GCI (0 at a GCI
#'     where a full local period is not available, for instance the first and last).
#'   \item Linear interpolation (\code{stats::approx}, constant beyond the first and last GCI) of the
#'     per-GCI values onto a 10 ms grid starting at \code{beginTime}. The number of frames is
#'     \code{max(1, floor(n_samples / round(0.01 fs)))}.
#' }
#' This is the output grid of the removed \code{trk_mdq_vat()}, whose values this wrapper
#' reproduces closely. That function was a port with its own SE-VQ
#' (467 GCIs against the Toolkit's 430 on its test recording); here the GCIs are the Toolkit's.
#' There is no variable-F0 or creak option and the MDQ is not computed for GCIs supplied by the user.
#' The per-GCI MDQ equals MATLAB COVAREP in the committed golden fixtures, except at
#' 3 of 29 GCIs of the 44.1 kHz excerpt, where the wavelet maximum falls one sample
#' away (MDQ differs by up to 0.016; the cause is covarepr's LP residual at order 46, not the
#' MDQ code); see \code{tests/testthat/golden/covarep}. MDQ is
#' computed at every GCI that SE-VQ returns, voiced or not: the track is
#' linearly interpolated across unvoiced gaps, is ramped to 0 at the track ends (the first and last
#' GCI get 0) and is not meaningful outside voiced regions.
#'
#' @inheritParams trk_covarep_gci_se_vq
#' @param explicitExt Character. Output file extension. Default \code{"mdq"}.
#'
#' @return If \code{toFile = FALSE}: an \code{AsspDataObj} with one track:
#'   \describe{
#'     \item{\code{mdq}}{REAL32, MDQ, n_frames x 1. Higher values indicate more dispersed
#'       wavelet maxima (breathier voice).}
#'   }
#'   Frame rate: 100 Hz (10 ms hop); the first frame is at \code{beginTime}. The object
#'   carries the sample rate of the audio as \code{origFreq}, the number of GCIs as
#'   \code{n_gci} and the mean F0 used as \code{F0mean} (these two attributes are not
#'   written to a file).
#'   If \code{toFile = TRUE}: the number of files written, invisibly.
#'   A file that fails (too few GCIs, no voiced frames when \code{f0mean} is \code{NULL},
#'   digitally silent, too short) gives a warning and \code{NULL} (\code{FALSE} when writing);
#'   the batch continues.
#'
#' @references Kane, J. and Gobl, C. (2013). Wavelet maxima dispersion for breathy to tense
#'   voice discrimination. \emph{IEEE Transactions on Audio, Speech, and Language Processing},
#'   21(6), 1170-1179.
#' @seealso \code{\link{trk_covarep_gci_se_vq}}
#' @examples
#' \dontrun{
#' trk_covarep_mdq(
#'   system.file("samples", "sustained", "a1.wav", package = "superassp"),
#'   toFile = FALSE
#' )
#' }
#' @usage trk_covarep_mdq(
#'   listOfFiles,
#'   beginTime = 0,
#'   endTime = 0,
#'   minF = 50,
#'   maxF = 500,
#'   f0mean = NULL,
#'   toFile = FALSE,
#'   explicitExt = "mdq",
#'   outputDirectory = NULL,
#'   verbose = TRUE
#' )
#' @export
trk_covarep_mdq <- function(listOfFiles,
                            beginTime = 0.0,
                            endTime = 0.0,
                            minF = 50,
                            maxF = 500,
                            f0mean = NULL,
                            toFile = FALSE,
                            explicitExt = "mdq",
                            outputDirectory = NULL,
                            verbose = TRUE) {

  .require_covarepr("trk_covarep_mdq")
  fn <- "trk_covarep_mdq"
  .cvp_check_sevq_args(minF, maxF, f0mean)

  .cvp_trk_batch(
    fn, listOfFiles, beginTime, endTime, toFile, explicitExt,
    outputDirectory, verbose,
    analyse = function(w, file, begin) {
      x <- w$x; fs <- w$fs
      s <- .cvp_sevq_gci(x, fs, minF, maxF, f0mean, NULL, fn = fn, file = file)
      if (length(s$gci) < 3L) cli::cli_abort("too few glottal closure instants ({length(s$gci)}) for MDQ.")
      res <- .cvp_call(
        covarepr::cvp_lpcresidual(x, round(0.025 * fs), round(0.005 * fs), round(fs / 1000) + 2),
        fn = fn, file = file, fs = fs)$res
      m <- .cvp_call(covarepr::cvp_mdq(res, fs, (s$gci - 1) / fs), fn = fn, file = file, fs = fs)
      n_frames <- max(1L, floor(length(x) / round(0.010 * fs)))
      target_t <- seq(0, by = 0.010, length.out = n_frames)
      mdq_t <- stats::approx(m[, "time"], m[, "mdq"], xout = target_t, rule = 2)$y
      mdq_t[is.na(mdq_t)] <- 0
      out_obj <- list(mdq = matrix(mdq_t, ncol = 1L))
      attr(out_obj, "trackFormats") <- "REAL32"
      attr(out_obj, "sampleRate")   <- 100
      attr(out_obj, "origFreq")     <- as.numeric(fs)
      attr(out_obj, "startTime")    <- as.numeric(begin)
      attr(out_obj, "startRecord")  <- 1L
      attr(out_obj, "endRecord")    <- as.integer(n_frames)
      attr(out_obj, "fileInfo")     <- c(20L, 2L)
      attr(out_obj, "n_gci")        <- length(s$gci)
      attr(out_obj, "F0mean")       <- s$f0mean
      class(out_obj) <- "AsspDataObj"
      out_obj
    }
  )
}

# Set function attributes
attr(trk_covarep_mdq, "ext") <- "mdq"
attr(trk_covarep_mdq, "tracks") <- "mdq"
attr(trk_covarep_mdq, "outputType") <- "SSFF"
attr(trk_covarep_mdq, "nativeFiletypes") <- character()
