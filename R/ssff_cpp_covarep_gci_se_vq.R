#' Glottal closure instants by SE-VQ (Kane and Gobl) through covarepr
#'
#' Detects glottal closure instants (GCIs) with COVAREP's \code{se_vq} (the SE-VQ
#' algorithm of the Voice Analysis Toolkit: LP residual, mean-based-signal search
#' intervals, dynamic programming over residual peaks, optional creak post-processing)
#' through the \pkg{covarepr} package; it requires covarepr. Audio is read at full bit
#' depth, channel 1, and is not resampled or normalised.
#'
#' @details
#' The composition is the one MATLAB Voice Analysis Toolkit uses, and on the Toolkit's
#' own test recording it returns the same 430 GCIs sample for sample:
#' \enumerate{
#'   \item \code{F0mean}: the median of the voiced SRH F0 values
#'     (\code{covarepr::cvp_pitch_srh()}, \code{minF}-\code{maxF}, 10 ms hop) with
#'     \code{minF < F0 < maxF}, unless \code{f0mean} is given. No polarity flip is applied.
#'   \item \code{covarepr::cvp_se_vq(x, fs, F0mean)}, which returns zero-based times,
#'     \code{(sample - 1) / fs}. The 1-based sample indices of the result are
#'     \code{round(t * fs) + 1}.
#' }
#' SE-VQ applies no voicing decision: it also places GCIs in unvoiced or noisy stretches
#' (on a noise signal with \code{f0mean} given it returns about one GCI per period of
#' \code{f0mean}). F0mean only sets the expected period.
#'
#' This differs from \code{\link{lst_covarep_gci_sedreams}}, which uses the SEDREAMS
#' detector, a different algorithm, with a polarity decision and a voicing filter.
#'
#' Differences from the removed \code{trk_gci_vat()}: there is no variable-F0 variant
#' (\code{var_f0}) and no \code{F0max}/\code{F0min} argument (covarepr fixes 20-500 Hz),
#' the LP residual is not returned (it can be computed with
#' \code{covarepr::cvp_lpcresidual()}), and the mean-based signal is not exposed. On the
#' Toolkit's test recording covarepr is exact against the MATLAB toolkit where the port was
#' not (467 GCIs against MATLAB's 430). The result matches MATLAB COVAREP in the committed golden
#' fixtures; see \code{tests/testthat/golden/covarep}.
#'
#' With \code{use_creak = TRUE} the creak detector of covarepr
#' (\code{covarepr::cvp_detect_creaky_voice()}, run in pieces below 10000 samples as in
#' \code{\link{trk_covarep_creak}}) supplies a binary creak decision per sample (each
#' 10 ms frame decision held over the frame), and GCIs that fall in creaky stretches are
#' removed when the resonator output is weak there (COVAREP's \code{GCI_creak_postproc}).
#' That detector agrees with MATLAB only for signals under 10000 samples (see
#' \code{\link{trk_covarep_creak}}); the option is checked against MATLAB on one short creaky
#' signal only.
#'
#' @inheritParams trk_acf
#' @param minF,maxF Numeric. F0 range of the SRH estimate that gives \code{F0mean}, in Hz.
#'   Defaults 50 and 500 (COVAREP's script values).
#' @param f0mean Numeric or \code{NULL}. Mean F0 in Hz for SE-VQ; \code{NULL} (default)
#'   estimates it from SRH as described above. A single value, used for every file.
#' @param use_creak Logical. If \code{TRUE}, feed a creak decision into the SE-VQ
#'   post-processing (see Details). Default \code{FALSE}.
#' @param toFile Logical. If \code{TRUE}, write SSFF output files and return the
#'   number written invisibly. If \code{FALSE}, return an \code{AsspDataObj}.
#'   Default \code{FALSE}.
#' @param explicitExt Character. Output file extension. Default \code{"gcv"}.
#'
#' @return If \code{toFile = FALSE}: an \code{AsspDataObj} with one track:
#'   \describe{
#'     \item{\code{gci}}{INT16, one value per audio sample: 1 at each detected GCI,
#'       0 elsewhere (n_samples x 1).}
#'   }
#'   Frame rate: the sample rate of the audio. The track holds one INT16 value per sample and is
#'   mostly zeros (about 88 KB per second of audio at 44.1 kHz in a file); use the
#'   \code{gci_sample} attribute when only the GCI positions are needed. The object carries the 1-based sample indices of the
#'   GCIs as the attribute \code{gci_sample} (they are the positions of the 1s in the track),
#'   the number of GCIs as \code{n_gci} and the mean F0 used as \code{F0mean}; these
#'   attributes are not written to a file, the track is.
#'   If \code{toFile = TRUE}: the number of files written, invisibly.
#'   A file that fails (a signal too short for the analysis, no voiced frames when
#'   \code{f0mean} is \code{NULL}, digitally silent, no GCI found) gives a warning and
#'   \code{NULL} (\code{FALSE} when writing); the batch continues.
#'
#' @references Kane, J. and Gobl, C. (2013). Evaluation of glottal closure instant detection
#'   in a range of voice qualities. \emph{Speech Communication}, 55(2), 295-314.
#' @seealso \code{\link{trk_covarep_mdq}}, \code{\link{lst_covarep_gci_sedreams}}
#' @examples
#' \dontrun{
#' g <- trk_covarep_gci_se_vq(
#'   system.file("samples", "sustained", "a1.wav", package = "superassp"),
#'   toFile = FALSE
#' )
#' attr(g, "gci_sample")
#' }
#' @usage trk_covarep_gci_se_vq(
#'   listOfFiles,
#'   beginTime = 0,
#'   endTime = 0,
#'   minF = 50,
#'   maxF = 500,
#'   f0mean = NULL,
#'   use_creak = FALSE,
#'   toFile = FALSE,
#'   explicitExt = "gcv",
#'   outputDirectory = NULL,
#'   verbose = TRUE
#' )
#' @param beginTime Start time for the extracted portion in seconds. Default: NULL (beginning of signal). Note: uses `beginTime`/`endTime` (seconds) matching DSP function conventions, unlike [read_audio()] which uses `begin`/`end`.
#' @param endTime The end time of the section of the sound files that should be analysed (in seconds). Use 0 for end of file.
#' @param outputDirectory The directory where the slice file should be stored. If not defiled (NULL), the sparse slice file will placed in the same folder as the media file.
#' @param verbose Logical. Show a progress bar (sequential path) or a progress-aware parallel apply (`pbapply`/`pbmcapply`, if installed).
#' @export
trk_covarep_gci_se_vq <- function(listOfFiles,
                                  beginTime = 0.0,
                                  endTime = 0.0,
                                  minF = 50,
                                  maxF = 500,
                                  f0mean = NULL,
                                  use_creak = FALSE,
                                  toFile = FALSE,
                                  explicitExt = "gcv",
                                  outputDirectory = NULL,
                                  verbose = TRUE) {

  .require_covarepr("trk_covarep_gci_se_vq")
  fn <- "trk_covarep_gci_se_vq"
  .cvp_check_sevq_args(minF, maxF, f0mean)
  if (!is.logical(use_creak) || length(use_creak) != 1L || is.na(use_creak)) {
    cli::cli_abort("{.arg use_creak} must be TRUE or FALSE.")
  }

  .cvp_trk_batch(
    fn, listOfFiles, beginTime, endTime, toFile, explicitExt,
    outputDirectory, verbose,
    analyse = function(w, file, begin) {
      creak <- if (use_creak) .cvp_creak_per_sample(w$x, w$fs, fn = fn, file = file) else NULL
      s <- .cvp_sevq_gci(w$x, w$fs, minF, maxF, f0mean, creak, fn = fn, file = file)
      ind <- integer(length(w$x))
      ind[s$gci] <- 1L
      out_obj <- list(gci = matrix(ind, ncol = 1L))
      attr(out_obj, "trackFormats") <- "INT16"
      attr(out_obj, "sampleRate")   <- as.numeric(w$fs)
      attr(out_obj, "origFreq")     <- as.numeric(w$fs)
      attr(out_obj, "startTime")    <- as.numeric(begin)
      attr(out_obj, "startRecord")  <- 1L
      attr(out_obj, "endRecord")    <- length(ind)
      attr(out_obj, "fileInfo")     <- c(20L, 2L)
      attr(out_obj, "gci_sample")   <- s$gci
      attr(out_obj, "n_gci")        <- length(s$gci)
      attr(out_obj, "F0mean")       <- s$f0mean
      class(out_obj) <- "AsspDataObj"
      out_obj
    }
  )
}

# Internal: argument checks shared by trk_covarep_gci_se_vq() and trk_covarep_mdq().
.cvp_check_sevq_args <- function(minF, maxF, f0mean) {
  pos <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
  if (!pos(minF) || !pos(maxF) || minF >= maxF) {
    cli::cli_abort("{.arg minF} must be positive and below {.arg maxF}.")
  }
  if (!is.null(f0mean) && !pos(f0mean)) {
    cli::cli_abort("{.arg f0mean} must be NULL or a single positive number (Hz).")
  }
  invisible(TRUE)
}

# Internal: SE-VQ GCIs as MATLAB VAT composes them (see trk_covarep_gci_se_vq).
# F0mean = median voiced SRH F0 of the unflipped signal (unless given); GCI = cvp_se_vq();
# covarepr times are zero-based, so the 1-based sample index is round(t * fs) + 1.
# Returns list(gci = sorted unique 1-based sample indices (integer), f0mean).
.cvp_sevq_gci <- function(x, fs, minF, maxF, f0mean, creak, fn, file = "") {
  if (!any(x != 0)) cli::cli_abort("the signal is digitally silent.")
  if (is.null(f0mean)) {
    srh <- .cvp_call(covarepr::cvp_pitch_srh(x, fs, minF, maxF, 10), fn = fn, file = file, fs = fs)
    v <- srh$F0s > minF & srh$F0s < maxF & srh$VUVDecisions == 1
    if (!any(v)) cli::cli_abort("no voiced frames, so no F0 mean; supply {.arg f0mean}.")
    f0mean <- stats::median(srh$F0s[v])
  }
  g <- .cvp_call(covarepr::cvp_se_vq(x, fs, f0mean, creak), fn = fn, file = file, fs = fs)
  gci <- round(as.numeric(g) * fs) + 1
  gci <- as.integer(sort(unique(gci[is.finite(gci) & gci >= 1 & gci <= length(x)])))
  if (length(gci) == 0L) cli::cli_abort("SE-VQ found no glottal closure instants.")
  list(gci = gci, f0mean = f0mean)
}

# Internal: binary creak decision per sample (length(x)) from covarepr's detector.
# Signals of 10000 samples or more go through .cvp_creak_segmented() (as trk_covarep_creak()).
# creak_bin row k = (decision, last sample of the k-th 10 ms frame); a decision is held over the
# samples (previous frame end, this frame end], the last one over the remainder.
.cvp_creak_per_sample <- function(x, fs, fn, file = "") {
  detect <- function(xx, f) .cvp_call(covarepr::cvp_detect_creaky_voice(xx, f), fn = fn, file = file, fs = f)
  r <- if (length(x) >= 10000L) .cvp_creak_segmented(x, fs, detect) else detect(x, fs)
  b <- r$creak_bin
  if (nrow(b) == 0L) cli::cli_abort("no creak frames.")
  n <- length(x)
  out <- integer(n)
  prev <- 0L
  for (k in seq_len(nrow(b))) {
    s <- min(as.integer(round(b[k, 2L])), n)
    if (s > prev) {
      out[(prev + 1L):s] <- as.integer(b[k, 1L])
      prev <- s
    }
  }
  if (prev < n) out[(prev + 1L):n] <- as.integer(b[nrow(b), 1L])
  out
}

# Set function attributes
attr(trk_covarep_gci_se_vq, "ext") <- "gcv"
attr(trk_covarep_gci_se_vq, "tracks") <- "gci"
attr(trk_covarep_gci_se_vq, "outputType") <- "SSFF"
attr(trk_covarep_gci_se_vq, "nativeFiletypes") <- character()
