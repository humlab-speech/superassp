#' Extract harmonic model phase distortion features (HMPD): F0, AE, PDM, PDD
#'
#' Returns the F0 contour, the amplitude envelope (AE), the phase distortion mean
#' (PDM) and the phase distortion deviation (PDD) per frame using the HMPD vocoder
#' analysis \insertCite{Degottex2014COVAREP}{superassp}. Suitable for voice quality
#' characterization and vocoder-based resynthesis. The computation is done by the
#' \pkg{covarepr} package (a port of MATLAB COVAREP's \code{hmpd_analysis}); it
#' requires covarepr. Audio is read at full bit depth, channel 1.
#'
#' @details
#' HMPD fits harmonic sinusoids (adaptive least squares, four analysis instants per
#' period), then encodes the amplitude envelope, the phase distortion mean and its
#' deviation on a regular 5 ms grid. Without \code{f0s}, covarepr estimates F0 with
#' SRH (50-500 Hz search limited by \code{f0min}/\code{f0max}, 5 ms hop) on the signal
#' as read; the wrapper does \emph{not} correct polarity (neither does COVAREP's
#' \code{hmpd_analysis}), applies no resampling and no amplitude normalisation.
#'
#' The default options are those of COVAREP's feature-extraction script (the ones
#' the golden MATLAB comparison uses): cepstral amplitude coding (\code{amp_enc_method
#' = 2}, \code{amp_log}, \code{amp_order = 39}, 40 AE columns), log-harmonic PDM
#' (\code{pdm_order = 24}, 25 columns) and PDD (\code{pdd_order = 12}, 13 columns).
#' The previous implementation gave 25 AE columns. Any entry of
#' \code{covarepr::cvp_hmpd_options()} can be changed with \code{options}.
#'
#' The phase features draw random phases for harmonics without data (R's generator,
#' as MATLAB draws with \code{rand}); results therefore differ between runs unless
#' \code{seed} is given. A \code{seed} is applied around each file's analysis and the
#' caller's random stream is restored afterwards. Matching MATLAB numerically needs
#' MATLAB's recorded draws, which is only possible inside covarepr's own tests. PDD
#' in the first and last few frames is ill-conditioned (QUIRKS M5.3 of covarepr) and
#' is not reproducible against MATLAB.
#'
#' Signals too short for the smoothing filters (roughly 0.15 s of voiced speech or less;
#' COVAREP's feature-extraction script needs about 0.75 s, \code{hmpd_analysis} itself
#' less) or without a voiced segment make covarepr error: the file gets a warning and a
#' \code{NULL} slot.
#'
#' @inheritParams trk_acf
#' @param f0s Optional numeric matrix with at least 2 columns (time in seconds from
#'   the start of the analysed window, F0 in Hz, 0 for unvoiced), used for every file.
#'   If \code{NULL} (default), F0 is estimated by covarepr (SRH).
#' @param f0min,f0max Numeric. F0 search range in Hz (also used by the SRH estimate when
#'   \code{f0s} is \code{NULL}). Defaults 60 and 440.
#' @param options Named list overriding entries of \code{covarepr::cvp_hmpd_options()}
#'   (applied after \code{f0min}/\code{f0max} and the script defaults above).
#' @param seed \code{NULL} (default, unseeded) or a number. A number makes the random
#'   phases reproducible: \code{set.seed(seed)} is called before each file's analysis
#'   and \code{.Random.seed} restored afterwards.
#' @param toFile Logical. If \code{TRUE}, write SSFF output files and return the
#'   number written invisibly. If \code{FALSE}, return an \code{AsspDataObj}.
#'   Default \code{FALSE}.
#' @param explicitExt Character. Output file extension. Default \code{"hpd"}.
#'
#' @return If \code{toFile = FALSE}: an \code{AsspDataObj} with tracks:
#'   \describe{
#'     \item{\code{f0}}{REAL64, F0 in Hz (0 where unvoiced), n_frames x 1.}
#'     \item{\code{ae}}{REAL64, amplitude envelope (cepstrally coded), n_frames x 40.}
#'     \item{\code{pdm}}{REAL64, phase distortion mean (log-harmonic scale), radians,
#'       n_frames x 25.}
#'     \item{\code{pdd}}{REAL64, phase distortion deviation; larger values mean more
#'       noise-like phase scatter, n_frames x 13.}
#'   }
#'   Frame rate: 200 Hz (covarepr's regular 5 ms grid; the frames are not interpolated).
#'   The first frame is at \code{beginTime} plus covarepr's first frame time, so
#'   \code{start_time} carries that offset. The object also carries \code{origFreq}, the
#'   sample rate of the audio file.
#'   If \code{toFile = TRUE}: the number of files written, invisibly.
#'   A file that fails gives a warning and \code{NULL} (\code{FALSE} when writing);
#'   the batch continues.
#'
#' @examples
#' \dontrun{
#' hmpd <- trk_hmpd("speech.wav", seed = 1)
#' }
#'
#' @references \insertAllCited{}
#' @usage trk_hmpd(
#'   listOfFiles,
#'   f0s = NULL,
#'   beginTime = 0,
#'   endTime = 0,
#'   f0min = 60,
#'   f0max = 440,
#'   toFile = FALSE,
#'   explicitExt = "hpd",
#'   outputDirectory = NULL,
#'   verbose = TRUE,
#'   options = list(),
#'   seed = NULL
#' )
#' @param beginTime Start time for the extracted portion in seconds. Default: NULL (beginning of signal). Note: uses `beginTime`/`endTime` (seconds) matching DSP function conventions, unlike [read_audio()] which uses `begin`/`end`.
#' @param endTime The end time of the section of the sound files that should be analysed (in seconds). Use 0 for end of file.
#' @param outputDirectory The directory where the slice file should be stored. If not defiled (NULL), the sparse slice file will placed in the same folder as the media file.
#' @param verbose Logical. Show a progress bar (sequential path) or a progress-aware parallel apply (`pbapply`/`pbmcapply`, if installed).
#' @export
trk_hmpd <- function(listOfFiles,
                     f0s = NULL,
                     beginTime = 0.0,
                     endTime = 0.0,
                     f0min = 60,
                     f0max = 440,
                     toFile = FALSE,
                     explicitExt = "hpd",
                     outputDirectory = NULL,
                     verbose = TRUE,
                     options = list(),
                     seed = NULL) {

  .require_covarepr("trk_hmpd")
  fn <- "trk_hmpd"
  if (!is.null(seed) && !(is.numeric(seed) && length(seed) == 1L && is.finite(seed))) {
    cli::cli_abort("{.arg seed} must be {.code NULL} or a single number.")
  }
  if (!is.null(f0s)) {
    f0s <- tryCatch(as.matrix(f0s), error = function(e) NULL)
    if (is.null(f0s) || !is.numeric(f0s) || ncol(f0s) < 2L || nrow(f0s) < 2L || anyNA(f0s)) {
      cli::cli_abort("{.arg f0s} must be {.code NULL} or a numeric matrix of times (s) and F0 (Hz) with 2 columns and at least 2 rows.")
    }
    f0s <- f0s[, 1:2, drop = FALSE]
  }
  if (!is.numeric(f0min) || !is.numeric(f0max) || length(f0min) != 1L || length(f0max) != 1L ||
      !is.finite(f0min) || !is.finite(f0max) || f0min <= 0 || f0min >= f0max) {
    cli::cli_abort("{.arg f0min} must be positive and below {.arg f0max}.")
  }
  if (!is.list(options) || (length(options) > 0L && is.null(names(options)))) {
    cli::cli_abort("{.arg options} must be a named list.")
  }
  defaults <- .cvp_call(covarepr::cvp_hmpd_options(), fn = fn)
  bad <- setdiff(names(options), names(defaults))
  if (length(bad)) {
    cli::cli_abort("Unknown {.arg options} entr{?y/ies}: {.val {bad}}.")
  }
  # COVAREP's feature-extraction script settings, then f0 range, then the caller's overrides
  opt <- utils::modifyList(defaults, list(
    f0min = f0min, f0max = f0max, usemex = FALSE, amp_enc_method = 2, amp_log = TRUE, amp_order = 39,
    pdd_log = TRUE, pdd_order = 12, pdm_log = TRUE, pdm_order = 24))
  opt <- utils::modifyList(opt, options)

  .cvp_trk_batch(
    fn, listOfFiles, beginTime, endTime, toFile, explicitExt,
    outputDirectory, verbose,
    analyse = function(w, file, begin) {
      r <- .cvp_with_seed(seed, .cvp_call(
        covarepr::cvp_hmpd_analysis(w$x, w$fs, f0s, opt),
        fn = fn, file = file, fs = w$fs))
      t <- as.numeric(r$f0s[, 1L])
      if (length(t) == 0L) cli::cli_abort("HMPD analysis returned no frames.")
      out_obj <- list(
        f0 = matrix(as.numeric(r$f0s[, 2L]), ncol = 1L),
        ae = unname(as.matrix(r$AE)),
        pdm = unname(as.matrix(r$PDM)),
        pdd = unname(as.matrix(r$PDD))
      )
      attr(out_obj, "trackFormats") <- rep("REAL64", 4L)
      attr(out_obj, "sampleRate")   <- if (length(t) > 1L) 1 / stats::median(diff(t)) else 1 / opt$regularstepsize
      attr(out_obj, "origFreq")     <- as.numeric(w$fs)
      attr(out_obj, "startTime")    <- as.numeric(begin) + t[1L]
      attr(out_obj, "startRecord")  <- 1L
      attr(out_obj, "endRecord")    <- length(t)
      attr(out_obj, "fileInfo")     <- c(20L, 2L)
      class(out_obj) <- "AsspDataObj"
      out_obj
    }
  )
}

# Set function attributes
attr(trk_hmpd, "ext") <- "hpd"
attr(trk_hmpd, "tracks") <- c("f0", "ae", "pdm", "pdd")
attr(trk_hmpd, "outputType") <- "SSFF"
attr(trk_hmpd, "nativeFiletypes") <- character()
