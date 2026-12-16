#' Track GCI-anchored voice quality measures as a time series
#'
#' Computes five glottal voice quality parameters (NAQ, QOQ, H1H2, HRF, PSP) at
#' each glottal closure instant and interpolates them onto a regular 10 ms frame
#' grid. GCIs are detected automatically via SEDREAMS when not supplied. Use this
#' function for time-varying voice quality trajectories; for scalar summaries see
#' \code{lst_covarep_vq()}.
#'
#' @inheritParams trk_acf
#' @param gci_times Optional numeric vector (or list of vectors, one per file,
#'   \code{NULL} entries allowed) of GCI times in seconds, \code{gci / fs} with
#'   \code{gci} a 1-based sample index (the first sample is at 1/fs), relative to
#'   the start of the analysed window. They must be finite and positive; they are
#'   sorted and de-duplicated and at least two are needed. If \code{NULL}
#'   (default), GCIs are computed internally via SEDREAMS (mean F0 from SRH).
#' @param toFile Logical. If \code{TRUE}, write SSFF output files and return the
#'   paths written invisibly. If \code{FALSE}, return an \code{AsspDataObj}.
#'   Default \code{FALSE}.
#' @param explicitExt Character. Output file extension. Default \code{"vqg"}.
#'
#' @return If \code{toFile = FALSE}: an \code{AsspDataObj} with tracks:
#'   \describe{
#'     \item{\code{naq}}{REAL32, Normalized Amplitude Quotient, n_frames × 1.
#'       Low = creaky, high = breathy. Over the package's eight golden test
#'       recordings, 90 \% of non-zero values lie in 0.02–0.16 (maximum 0.19).}
#'     \item{\code{qoq}}{REAL32, Quasi-Open Quotient, n_frames × 1.
#'       Fraction of pitch period in open phase. Over the golden recordings, 90 \%
#'       of non-zero values lie in 0.09–0.66; isolated frames reach about 3.}
#'     \item{\code{h1h2}}{REAL32, H1–H2 spectral difference in dB, n_frames × 1.
#'       Positive = brighter/breathier, negative = darker/creakier. Over the golden
#'       recordings, 90 \% of non-zero values lie in -2.7 to 5.4 dB (extremes -28
#'       and 10 dB).}
#'     \item{\code{hrf}}{REAL32, Harmonic Richness Factor, dimensionless, n_frames × 1.
#'       Not bounded by 1: over the golden recordings, 90 \% of values lie in
#'       22–76 (maximum 152); an impulse-train glottal flow gives about 40.}
#'     \item{\code{psp}}{REAL32, Parabolic Spectral Peak, dimensionless, n_frames × 1.
#'       Over the golden recordings, 90 \% of non-zero values lie in 0.07–0.40
#'       (maximum 0.79).}
#'   }
#'   Frame rate: 100 Hz (10 ms grid), \code{origFreq} = audio sample rate.
#'   If \code{toFile = TRUE}: character vector of output file paths, returned invisibly.
#'
#' @details
#' The pipeline is COVAREP's, via the \pkg{covarepr} package: polarity (RESKEW),
#' SEDREAMS closure instants, IAIF anchored on them, then
#' \code{covarepr::cvp_get_vq_params()}. Values are linearly interpolated at the
#' instants \code{gci / fs} (covarepr stamps each value one sample after its
#' instant; that stamp is not used) to the 10 ms grid; instants with a zero value
#' (period outside 20-500 Hz) are ignored, and all-zero output results when none
#' remains. A file with fewer than two closure instants (e.g. no voiced
#' frames) gives a warning and \code{NULL}; the rest of a batch is still
#' processed. The sample rate must be a whole number of Hz.
#'
#' @references \insertAllCited{}
#' @examples
#' \dontrun{
#' trk_covarep_vq_gci(
#'   system.file("samples", "sustained", "a1.wav", package = "superassp"),
#'   toFile = FALSE
#' )
#' }
#' @usage trk_covarep_vq_gci(
#'   listOfFiles,
#'   gci_times = NULL,
#'   beginTime = 0,
#'   endTime = 0,
#'   toFile = FALSE,
#'   explicitExt = "vqg",
#'   outputDirectory = NULL,
#'   verbose = TRUE
#' )
#' @param beginTime Start time for the extracted portion in seconds. Default: NULL (beginning of signal). Note: uses `beginTime`/`endTime` (seconds) matching DSP function conventions, unlike [read_audio()] which uses `begin`/`end`.
#' @param endTime The end time of the section of the sound files that should be analysed (in seconds). Use 0 for end of file.
#' @param outputDirectory The directory where the slice file should be stored. If not defiled (NULL), the sparse slice file will placed in the same folder as the media file.
#' @param verbose Logical. Show a progress bar (sequential path) or a progress-aware parallel apply (`pbapply`/`pbmcapply`, if installed).
#' @export
trk_covarep_vq_gci <- function(listOfFiles,
                               gci_times = NULL,
                               beginTime = 0.0,
                               endTime = 0.0,
                               toFile = FALSE,
                               explicitExt = "vqg",
                               outputDirectory = NULL,
                               verbose = TRUE) {

  .require_covarepr("trk_covarep_vq_gci")
  if (is.null(listOfFiles) || length(listOfFiles) == 0) {
    cli::cli_abort("No input files specified in {.arg listOfFiles}")
  }
  listOfFiles <- fast_strip_file_protocol(listOfFiles)
  listOfFiles <- normalizePath(path.expand(listOfFiles), mustWork = FALSE)
  files_exist <- file.exists(listOfFiles)
  if (!all(files_exist)) {
    cli::cli_abort(c(
      "!" = "Some files do not exist:",
      "x" = "{.file {fast_basename(listOfFiles[!files_exist])}}"
    ))
  }
  nFiles <- length(listOfFiles)

  beginTime <- fast_recycle_times(if (is.null(beginTime)) 0.0 else beginTime, nFiles)
  endTime <- fast_recycle_times(if (is.null(endTime)) 0.0 else endTime, nFiles)

  # Validate supplied GCIs before the loop: one vector for all files, or a list
  # with one vector per file (NULL entries = detect automatically).
  gci_list <- NULL
  if (!is.null(gci_times)) {
    if (is.list(gci_times)) {
      if (length(gci_times) != nFiles) {
        cli::cli_abort("{.arg gci_times} is a list of length {length(gci_times)}; one entry per file ({nFiles}) is needed.")
      }
      gci_list <- lapply(gci_times, function(g) if (is.null(g)) NULL else .cvp_check_gci_times(g))
    } else {
      gci_list <- rep(list(.cvp_check_gci_times(gci_times)), nFiles)
    }
  }

  makeOutputDirectory(outputDirectory, FALSE, "trk_covarep_vq_gci")

  externalRes <- vector("list", nFiles)

  if (verbose && nFiles > 1) cli::cli_progress_bar("Voice quality tracks", total = nFiles)

  for (idx in seq_len(nFiles)) {
    file_path <- listOfFiles[idx]

    # One bad file (unreadable, no voiced frames, < 2 GCIs) must not stop the batch.
    externalRes[idx] <- list(tryCatch({
      w <- .cvp_load_wave(file_path, beginTime[idx], endTime[idx], fn = "trk_covarep_vq_gci")
      a <- .cvp_vq_analyse(w, gci_times = if (is.null(gci_list)) NULL else gci_list[[idx]],
                           fn = "trk_covarep_vq_gci", file = file_path)
      fs <- w$fs

      # Interpolate to the 10 ms frame grid (instants are gci / fs).
      frame_shift <- round(10 / 1000 * fs)
      n_frames <- ceiling(length(w$x) / frame_shift)
      frame_times <- (0:(n_frames - 1)) * 10 / 1000
      gci_sec <- a$gci / fs
      track <- function(m) {
        matrix(.vqg_interpolate_gci_values(gci_sec, m[, 2], frame_times, fs), ncol = 1)
      }
      assp_obj <- list(
        naq = track(a$vq$NAQ),
        qoq = track(a$vq$QOQ),
        h1h2 = track(a$vq$H1H2),
        hrf = track(a$vq$HRF),
        psp = track(a$vq$PSP)
      )
      class(assp_obj) <- "AsspDataObj"
      attr(assp_obj, "sampleRate") <- 100
      attr(assp_obj, "origFreq") <- as.numeric(fs)
      attr(assp_obj, "startTime") <- as.numeric(beginTime[idx])
      attr(assp_obj, "startRecord") <- 1L
      attr(assp_obj, "endRecord") <- as.integer(n_frames)
      attr(assp_obj, "trackFormats") <- rep("REAL32", 5)
      attr(assp_obj, "fileInfo") <- c(20L, 2L)

      if (toFile) {
        out_file <- generate_output_path(file_path, explicitExt, outputDirectory)
        write_ssff(assp_obj, out_file)
        out_file
      } else {
        assp_obj
      }
    }, error = function(e) {
      cli::cli_warn(c("{.fn trk_covarep_vq_gci}: {.file {basename(file_path)}} skipped.",
                      "x" = "{conditionMessage(e)}"))
      NULL
    }))

    if (verbose && nFiles > 1) cli::cli_progress_update()
  }

  if (verbose && nFiles > 1) cli::cli_progress_done()

  if (toFile) {
    invisible(unlist(externalRes[!vapply(externalRes, is.null, logical(1))]))
  } else if (nFiles == 1) {
    externalRes[[1]]
  } else {
    externalRes
  }
}

# Helper: Interpolate GCI-based values to regular frame grid
.vqg_interpolate_gci_values <- function(gci_times, gci_values, frame_times, fs) {
  # Remove NaN/Inf values
  valid_idx <- is.finite(gci_values) & gci_values != 0
  if (!any(valid_idx)) {
    # No valid values, return zeros
    return(rep(0, length(frame_times)))
  }

  gci_valid <- gci_times[valid_idx]
  val_valid <- gci_values[valid_idx]

  # Linear interpolation
  interp_result <- stats::approx(
    x = gci_valid,
    y = val_valid,
    xout = frame_times,
    method = "linear",
    rule = 2
  )

  interp_result$y[is.na(interp_result$y)] <- 0
  as.numeric(interp_result$y)
}

# Set function attributes
attr(trk_covarep_vq_gci, "ext") <- "vqg"
attr(trk_covarep_vq_gci, "tracks") <- c("naq", "qoq", "h1h2", "hrf", "psp")
attr(trk_covarep_vq_gci, "outputType") <- "SSFF"
attr(trk_covarep_vq_gci, "nativeFiletypes") <- character()
