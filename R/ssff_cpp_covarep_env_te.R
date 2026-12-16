#' Estimate the spectral envelope with COVAREP's True Envelope (cepstral) method
#'
#' Computes a smooth spectral envelope per short-time frame with the
#' True Envelope estimator of COVAREP (\code{env_te}, an iterative cepstral
#' smoothing that makes the envelope follow the harmonic peaks), through the
#' \pkg{covarepr} package; it requires covarepr. The envelope is useful for
#' voice quality and vocal-tract characterisation independent of F0.
#' Audio is read at full bit depth, channel 1, and is not resampled.
#'
#' @inheritParams trk_acf
#' @param frameSize Numeric. Analysis window length in milliseconds. Default 30 ms.
#' @param frameShift Numeric. Frame shift in milliseconds; sets output frame rate
#'   (about 1000 / frameShift Hz). Default 5 ms.
#' @param cep_order Integer. Cepstral order of the True Envelope (the \code{order}
#'   of covarepr's \code{cvp_env_te}). Lower values give smoother envelopes
#'   (safe range 12-40). Default 24.
#' @param toFile Logical. If \code{TRUE}, write SSFF output files and return the
#'   number written invisibly. If \code{FALSE}, return an \code{AsspDataObj}.
#'   Default \code{FALSE}.
#' @param explicitExt Character. Output file extension. Default \code{"ete"}.
#'
#' @return If \code{toFile = FALSE}: an \code{AsspDataObj} with tracks:
#'   \describe{
#'     \item{\code{env_te}}{REAL64, log10 magnitude of the True Envelope,
#'       n_frames x (n_fft / 2 + 1). The DFT size \code{n_fft} is 1024, or the
#'       next power of two above the frame length when that is longer (2048 for
#'       30 ms at 44.1 kHz). Units: log10(amplitude).}
#'     \item{\code{env_cc}}{REAL64, real cepstrum of the envelope (log magnitude),
#'       coefficients c0...c_\{cep_order\}, n_frames x (cep_order + 1).}
#'   }
#'   Frame rate: \code{fs / round(frameShift / 1000 * fs)} Hz (200 Hz at the
#'   default 5 ms, up to rounding). Frame \code{i} covers samples
#'   \code{(i-1) * hop + 1} to \code{(i-1) * hop + frameLength} and is placed at
#'   its centre sample \code{((i-1) * hop + (frameLength + 1) / 2) / fs}, so
#'   \code{start_time = beginTime + (frameLength + 1) / (2 * fs)}. The object
#'   carries the sample rate of the audio file as \code{origFreq}.
#'   If \code{toFile = TRUE}: the number of files written, invisibly.
#'   A file that fails (too short for one frame, or no frame converges) gives a
#'   warning and \code{NULL} (\code{FALSE} when writing); the batch continues.
#'
#' @details
#' \strong{This is not COVAREP's own envelope chain.} COVAREP estimates the
#' envelope in its MCEP feature chain: harmonic (sinusoidal) analysis frames from
#' \code{sin_analysis}, then \code{hspec2spec}, then \code{env_te}, then
#' \code{hspec2fwcep} to get frequency-warped cepstral coefficients. The
#' covarepr package does not export \code{hspec2spec} or \code{hspec2fwcep},
#' so that chain cannot be run from here. This function instead applies COVAREP's
#' True Envelope estimator (\code{cvp_env_te}, order \code{cep_order}, COVAREP's
#' default \code{mode} 513, \code{maxit} 200, \code{prec} 2) to the
#' short-time Fourier spectrum of Hamming-windowed frames (framing as in earlier
#' versions of this function). The \code{env_te} estimator itself matches MATLAB
#' (checked on fixed spectra); the framing and the \code{env_cc} track (a plain
#' cepstrum of the envelope, not a warped one) are this package's, so the output
#' is not COVAREP's MCEP coefficients. Full fidelity needs covarepr to export
#' \code{hspec2spec} and \code{hspec2fwcep}.
#'
#' The function is slow: every frame is a separate iterative covarepr call
#' (about 19 s for 4 s of audio at the default settings).
#'
#' Each frame is estimated on its own. A frame for which covarepr's estimator
#' fails (for example a digitally silent frame) has \code{NA} in both tracks and
#' is reported in one warning; a file with no estimable frame is skipped.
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
#'   frameSize = 30,
#'   frameShift = 5,
#'   cep_order = 24,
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
                               frameSize = 30,
                               frameShift = 5,
                               cep_order = 24,
                               toFile = FALSE,
                               explicitExt = "ete",
                               outputDirectory = NULL,
                               verbose = TRUE) {

  .require_covarepr("trk_covarep_env_te")
  fn <- "trk_covarep_env_te"
  pos <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
  if (!pos(frameSize)) cli::cli_abort("{.arg frameSize} must be a positive number (ms).")
  if (!pos(frameShift)) cli::cli_abort("{.arg frameShift} must be a positive number (ms).")
  if (!pos(cep_order) || cep_order != round(cep_order)) {
    cli::cli_abort("{.arg cep_order} must be a positive whole number.")
  }

  .cvp_trk_batch(
    fn, listOfFiles, beginTime, endTime, toFile, explicitExt,
    outputDirectory, verbose,
    analyse = function(w, file, begin) {
      r <- .ete_analyze(w$x, w$fs, frameSize, frameShift, cep_order, fn = fn, file = file)
      out_obj <- list(env_te = r$env_te, env_cc = r$env_cc)
      attr(out_obj, "trackFormats") <- rep("REAL64", 2L)
      attr(out_obj, "sampleRate")   <- w$fs / r$hop
      attr(out_obj, "origFreq")     <- as.numeric(w$fs)
      attr(out_obj, "startTime")    <- as.numeric(begin) + r$first_centre / w$fs
      attr(out_obj, "startRecord")  <- 1L
      attr(out_obj, "endRecord")    <- nrow(r$env_te)
      attr(out_obj, "fileInfo")     <- c(20L, 2L)
      class(out_obj) <- "AsspDataObj"
      out_obj
    }
  )
}

# Internal: True Envelope per STFT frame with covarepr's cvp_env_te().
# Frames: Hamming window, hop = round(frameShift ms), DFT size = 1024 or the next
# power of two >= frame length. Returns env_te (log10|E|), env_cc (real cepstrum
# of log|E|, c0..c_order), hop and the 1-based centre sample of the first frame.
.ete_analyze <- function(wave, fs, frameSize, frameShift, cep_order, fn, file = "") {
  frameLength <- as.integer(round(frameSize / 1000 * fs))
  hopSize <- max(1L, as.integer(round(frameShift / 1000 * fs)))
  n <- length(wave)
  if (frameLength < 2L || n < frameLength) {
    cli::cli_abort("signal ({n} samples) is shorter than one {frameSize} ms frame ({frameLength} samples).")
  }
  n_frames <- (n - frameLength) %/% hopSize + 1L
  n_fft <- max(1024L, as.integer(2^ceiling(log2(frameLength))))
  n_bin <- n_fft %/% 2L + 1L
  win <- as.numeric(av::hamming(frameLength))

  env_te <- matrix(NA_real_, n_frames, n_bin)
  env_cc <- matrix(NA_real_, n_frames, cep_order + 1L)
  failed <- logical(n_frames)
  first_err <- NULL
  for (f in seq_len(n_frames)) {
    s0 <- (f - 1L) * hopSize
    seg <- wave[s0 + seq_len(frameLength)] * win
    S <- matrix(stats::fft(c(seg, numeric(n_fft - frameLength))), nrow = 1L)
    E <- tryCatch(
      .cvp_call(covarepr::cvp_env_te(S, cep_order, 513, 200, 2, 2)$E, fn = fn, file = file, fs = fs),
      error = function(e) { if (is.null(first_err)) first_err <<- conditionMessage(e); NULL }
    )
    if (is.null(E) || length(E) != n_bin || anyNA(E)) { failed[f] <- TRUE; next }
    lm <- log(pmax(Mod(as.vector(E)), .Machine$double.xmin))
    env_te[f, ] <- lm / log(10)
    full <- c(lm, lm[(n_bin - 1L):2L])
    env_cc[f, ] <- (Re(stats::fft(full, inverse = TRUE)) / n_fft)[seq_len(cep_order + 1L)]
  }
  if (all(failed)) {
    cli::cli_abort(c("no frame could be estimated.", "x" = "{first_err}"))
  }
  if (any(failed)) {
    cli::cli_warn(c(
      "{.fn {fn}}: {sum(failed)} of {n_frames} frame{?s} of {.file {basename(file)}} could not be estimated; {?it is/they are} NA.",
      "i" = "First failure: {first_err}"))
  }
  list(env_te = env_te, env_cc = env_cc, hop = hopSize,
       first_centre = (1 + frameLength) / 2)
}

# Set function attributes
attr(trk_covarep_env_te, "ext") <- "ete"
attr(trk_covarep_env_te, "tracks") <- c("env_te", "env_cc")
attr(trk_covarep_env_te, "outputType") <- "SSFF"
attr(trk_covarep_env_te, "nativeFiletypes") <- character()
