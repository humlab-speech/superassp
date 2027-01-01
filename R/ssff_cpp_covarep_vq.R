#' Extract voice quality parameters (NAQ, QOQ, H1-H2, HRF, PSP) per utterance
#'
#' Computes five glottal voice quality measures (NAQ, QOQ, H1-H2, HRF, PSP) as
#' in COVAREP (via the \pkg{covarepr} package) and summarises them per utterance.
#' For frame-by-frame trajectories see \code{\link{trk_covarep_vq_gci}}.
#'
#' @details
#' The pipeline is COVAREP's: polarity detection (RESKEW), SEDREAMS glottal
#' closure instants (or the supplied \code{gci}), IAIF
#' (\insertCite{Alku1992}{superassp}) anchored on the closure instants, then
#' \code{covarepr::cvp_get_vq_params()} gives one value of each measure per
#' closure instant. Each reported measure is the median over the instants with
#' a valid (non-zero) value; instants whose period lies outside 20-500 Hz give 0
#' in covarepr and are ignored, and \code{NA} is returned when no instant is
#' valid. Fewer than two closure instants (e.g. no voiced frames) give a
#' warning and \code{NULL} for that file; other files in a batch are still
#' processed. The sample rate must be a whole number of Hz.
#'
#' The median over non-zero values deviates from the covarepr vignette (median over
#' all finite values, zeros included). HRF on flat-spectrum frames is 24 on
#' macOS/Linux and may be 0 on Windows (covarepr QUIRKS; not verified here), so when such frames
#' occur the non-zero median of HRF can depend on the platform.
#'
#' Unit conventions: instants are \code{gci / fs} seconds with \code{gci} a
#' 1-based sample index (the first sample is at 1/fs), relative to the start of
#' the analysed window. covarepr reports the time of each value one sample
#' after its instant (COVAREP convention); this function does not use those
#' times.
#'
#' @inheritParams trk_acf
#' @param f0 Optional F0 estimate used as the mean F0 for GCI detection.
#'   A scalar, or a vector (median of the voiced, positive values is used).
#'   NULL (default): estimated automatically with SRH.
#' @param gci Optional glottal closure instants (at least two, positive,
#'   finite; sorted internally). Numeric vector of times in seconds
#'   (default) or of 1-based sample indices (\code{gci_in_samples = TRUE}).
#'   NULL: detected automatically with SEDREAMS.
#' @param gci_in_samples Logical; if TRUE, gci is in sample indices; if FALSE,
#'   gci is in seconds (default: FALSE)
#' @param toFile Logical. If TRUE, write results to JSTF file. Default FALSE.
#' @param explicitExt Character. File extension for output. Default "cvq".
#'
#' @return If \code{toFile=FALSE} (default), for single file: Named list with voice quality parameters.
#'   For multiple files: List of named lists (\code{NULL} for skipped files). If \code{toFile=TRUE}, invisibly returns the path(s) to the written JSTF file(s).
#'
#'   Each parameter list contains:
#'   \describe{
#'     \item{\code{glottal_flow_max}}{Peak glottal flow amplitude}
#'     \item{\code{glottal_flow_min}}{Minimum glottal flow value}
#'     \item{\code{glottal_derivative_peak}}{Maximum flow derivative (MFDR)}
#'     \item{\code{NAQ}}{Median Normalized Amplitude Quotient}
#'     \item{\code{QOQ}}{Median Quasi-Open Quotient}
#'     \item{\code{H1_H2}}{Median first two harmonics difference in dB}
#'     \item{\code{HRF}}{Median Harmonic Richness Factor}
#'     \item{\code{PSP}}{Median Parabolic Spectral Parameter}
#'   }
#'
#' @references
#' \insertCite{Alku1992}{superassp}
#'
#' \insertCite{Kane2013}{superassp}
#'
#' @seealso
#' \code{\link{trk_covarep_iaif}} for glottal waveforms,
#' \code{\link{trk_pitch_srh}} for F0 estimation
#'
#' @examples
#' \dontrun{
#' # Automatic F0 and GCIs
#' vq <- lst_covarep_vq("vowel.wav")
#' print(vq$HRF)
#' print(vq$PSP)
#'
#' # With a known mean F0 for GCI detection
#' vq <- lst_covarep_vq("vowel.wav", f0 = 150)
#' print(vq$H1_H2)
#'
#' # Batch processing
#' files <- c("a.wav", "e.wav", "i.wav", "o.wav", "u.wav")
#' vq_all <- lst_covarep_vq(files)
#' }
#'
#' @usage lst_covarep_vq(
#'   listOfFiles,
#'   beginTime = 0,
#'   endTime = 0,
#'   f0 = NULL,
#'   gci = NULL,
#'   gci_in_samples = FALSE,
#'   verbose = TRUE,
#'   toFile = FALSE,
#'   explicitExt = "cvq",
#'   outputDirectory = NULL
#' )
#' @param beginTime Start time for the extracted portion in seconds. Default: NULL (beginning of signal). Note: uses `beginTime`/`endTime` (seconds) matching DSP function conventions, unlike [read_audio()] which uses `begin`/`end`.
#' @param endTime The end time of the section of the sound files that should be analysed (in seconds). Use 0 for end of file.
#' @param verbose Logical. Show a progress bar (sequential path) or a progress-aware parallel apply (`pbapply`/`pbmcapply`, if installed).
#' @param outputDirectory The directory where the slice file should be stored. If not defiled (NULL), the sparse slice file will placed in the same folder as the media file.
#' @export
lst_covarep_vq <- function(listOfFiles,
                           beginTime = 0.0,
                           endTime = 0.0,
                           f0 = NULL,
                           gci = NULL,
                           gci_in_samples = FALSE,
                           verbose = TRUE,
                           toFile = FALSE,
                           explicitExt = "cvq",
                           outputDirectory = NULL) {

  .require_covarepr("lst_covarep_vq")
  # Validate JSTF parameters
  validate_jstf_parameters(toFile, explicitExt, outputDirectory, "lst_covarep_vq")

  # Normalize time parameters
  n_files <- length(listOfFiles)
  beginTime <- fast_recycle_times(beginTime, n_files)
  endTime <- fast_recycle_times(endTime, n_files)

  # Validate time window parameters
  validate_time_window(beginTime, endTime, n_files, "lst_covarep_vq")

  # Validate F0 if provided
  if (!is.null(f0)) {
    if (!is.numeric(f0)) cli::cli_abort("f0 must be numeric (scalar or vector)")
    if (any(f0[!is.na(f0)] < 0)) cli::cli_abort("f0 values must be non-negative")
  }

  # Validate GCI if provided
  if (!is.null(gci)) {
    if (!is.numeric(gci)) cli::cli_abort("gci must be numeric vector")
    .cvp_check_gci_times(gci, "gci")
  }

  # Initialize results
  results <- vector("list", n_files)

  # Progress bar
  if (verbose && n_files > 1) {
    cli::cli_alert_info("Extracting voice quality from {n_files} file{?s}")
    pb <- cli::cli_progress_bar("Voice quality extraction", total = n_files)
  }

  # Process files
  for (i in seq_along(listOfFiles)) {
    file_path <- listOfFiles[i]

    if (!file.exists(file_path)) {
      cli::cli_warn("File not found: {.file {file_path}}")
      results[i] <- list(NULL)
      if (verbose && n_files > 1) cli::cli_progress_update()
      next
    }

    tryCatch({
      w <- .cvp_load_wave(file_path, beginTime[i], endTime[i], fn = "lst_covarep_vq")
      sample_rate <- w$fs

      # f0 only sets the mean F0 that SEDREAMS needs (NULL: from SRH)
      f0mean <- NULL
      if (!is.null(f0)) {
        f0v <- f0[!is.na(f0) & f0 > 0]
        if (length(f0v) > 0) f0mean <- if (length(f0v) == 1L) as.numeric(f0v) else stats::median(f0v)
      }

      # User GCIs -> seconds (gci / fs, first sample at 1/fs)
      gci_sec <- NULL
      if (!is.null(gci)) {
        gci_sec <- .cvp_check_gci_times(if (gci_in_samples) gci / sample_rate else gci, "gci")
      }

      a <- .cvp_vq_analyse(w, gci_times = gci_sec, f0mean = f0mean,
                           fn = "lst_covarep_vq", file = file_path)
      # Per-utterance value: median over instants with a valid (non-zero) value
      med <- function(m) {
        v <- m[, 2][is.finite(m[, 2]) & m[, 2] != 0]
        if (length(v)) stats::median(v) else NA_real_
      }
      results[[i]] <- list(
        glottal_flow_max = max(a$g),
        glottal_flow_min = min(a$g),
        glottal_derivative_peak = max(abs(a$gd)),
        NAQ = med(a$vq$NAQ),
        QOQ = med(a$vq$QOQ),
        H1_H2 = med(a$vq$H1H2),
        HRF = med(a$vq$HRF),
        PSP = med(a$vq$PSP)
      )

    }, error = function(e) {
      cli::cli_warn(c("{.fn lst_covarep_vq}: {.file {basename(file_path)}} skipped.",
                      "x" = "{conditionMessage(e)}"))
      results[i] <<- list(NULL)
    })

    if (verbose && n_files > 1) cli::cli_progress_update()
  }

  if (verbose && n_files > 1) cli::cli_progress_done()

  # Handle JSTF file writing
  if (toFile) {
    output_paths <- write_lst_results_to_jstf(
      results = results,
      file_paths = listOfFiles,
      beginTime = beginTime,
      endTime = endTime,
      function_name = "lst_covarep_vq",
      parameters = list(f0_provided = !is.null(f0), gci_provided = !is.null(gci)),
      explicitExt = explicitExt,
      outputDirectory = outputDirectory,
      verbose = verbose
    )
    return(invisible(output_paths))
  }

  if (n_files == 1) return(results[[1]]) else return(results)
}

# Set function attributes
attr(lst_covarep_vq, "ext") <- "cvq"
attr(lst_covarep_vq, "outputType") <- "JSTF"
attr(lst_covarep_vq, "format") <- "JSON"
