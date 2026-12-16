##' Track fundamental frequency using the Summation of Residual Harmonics (SRH)
##'
##' Extracts F0 and a voiced/unvoiced decision using SRH (Drugman & Alwan 2011),
##' a two-pass harmonic-summation pitch estimator operating on the LPC residual.
##' SRH is robust in noisy conditions and produces an integrated VAD decision.
##' The computation is done by the \pkg{covarepr} package (a port of MATLAB
##' COVAREP's \code{pitch_srh}); it requires covarepr. Audio is read at full
##' bit depth, channel 1, and is not resampled here: covarepr resamples signals
##' above 16 kHz internally and leaves lower rates (e.g. 8 kHz) untouched.
##'
##' @inheritParams trk_pitch_rapt
##'
##' @return If \code{toFile = FALSE}: an \code{AsspDataObj} with tracks:
##'   \describe{
##'     \item{\code{f0}}{REAL64, fundamental frequency in Hz, n_frames x 1.
##'       Zero indicates unvoiced frames (SRH F0 estimate times the voicing decision).}
##'     \item{\code{vad}}{REAL64, voiced/unvoiced decision (0 = unvoiced, 1 = voiced).}
##'     \item{\code{srh}}{REAL64, SRH value (strength of the harmonic evidence).}
##'   }
##'   Frame rate: \code{1000 / windowShift} Hz. Frames are 100 ms long; the
##'   first frame is centred \code{time[1]} seconds into the analysed window
##'   (0.05 s for the default settings), so
##'   \code{start_time = beginTime + time[1]}.
##'   If \code{toFile = TRUE}: integer count of files written, returned invisibly.
##'   A file that fails (unreadable, shorter than 100 ms, ...) gives a warning and
##'   \code{NULL} (or \code{FALSE} counted as not written); other files still run.
##'
##' @details
##' The wrapper does \emph{not} correct signal polarity. MATLAB COVAREP's
##' pipeline runs SRH on \code{polarity * x}; for a recording that may be
##' inverted, call \code{\link{lst_polarity}} first and invert the input if it
##' returns -1.
##'
##' A signal without voiced frames (silence, noise) gives a warning
##' ("no voiced frames") and a valid all-unvoiced object. A file that cannot be
##' analysed gives a warning and \code{NULL} in its slot; in multi-file results
##' slots keep the position of \code{listOfFiles}.
##'
##' @usage trk_pitch_srh(
##'   listOfFiles,
##'   beginTime = 0,
##'   endTime = 0,
##'   minF = 50,
##'   maxF = 500,
##'   windowShift = 10,
##'   toFile = FALSE,
##'   explicitExt = "srh",
##'   outputDirectory = NULL,
##'   verbose = TRUE
##' )
##' @param beginTime Start time for the extracted portion in seconds. Default 0 (beginning of signal). Note: uses `beginTime`/`endTime` (seconds) matching DSP function conventions, unlike [read_audio()] which uses `begin`/`end`.
##' @param endTime The end time of the section of the sound files that should be analysed (in seconds). Use 0 for end of file.
##' @param minF Numeric. Lowest F0 to consider in Hz. Default 50.
##' @param maxF Numeric. Highest F0 to consider in Hz. Default 500.
##' @param windowShift Frame shift in ms. Default 10.
##' @param toFile Logical. If \code{TRUE}, write SSFF output files and return the count written. If \code{FALSE}, return an \code{AsspDataObj} (a list for several files). Default \code{FALSE}.
##' @param explicitExt By default, a character "d" will be prepended to the file name suffix when writing the output to file. The user can also specify an explicit extension which will be used instead.
##' @param outputDirectory The directory where the slice file should be stored. If not defiled (NULL), the sparse slice file will placed in the same folder as the media file.
##' @param verbose Logical. Show a progress bar (sequential path) or a progress-aware parallel apply (`pbapply`/`pbmcapply`, if installed).
##' @export
##' @examples
##' \dontrun{
##' # Extract F0 using SRH
##' trk_pitch_srh("recording.wav")
##'
##' # Process with custom F0 range
##' trk_pitch_srh("speech.wav", minF = 80, maxF = 300)
##' }
##'
##' @references
##' \insertCite{Drugman2011SRH}{superassp}
trk_pitch_srh <- function(listOfFiles,
                    beginTime = 0.0,
                    endTime = 0.0,
                    minF = 50,
                    maxF = 500,
                    windowShift = 10,
                    toFile = FALSE,
                    explicitExt = "srh",
                    outputDirectory = NULL,
                    verbose = TRUE) {

  .require_covarepr("trk_pitch_srh")

  if (is.null(listOfFiles) || length(listOfFiles) == 0) {
    cli::cli_abort("No input files specified in {.arg listOfFiles}")
  }
  if (!is.numeric(minF) || !is.numeric(maxF) || length(minF) != 1L || length(maxF) != 1L ||
      !(minF > 0) || !(maxF > minF)) {
    cli::cli_abort("{.arg minF} and {.arg maxF} must be single numbers with 0 < minF < maxF.")
  }
  if (!is.numeric(windowShift) || length(windowShift) != 1L || !is.finite(windowShift) || windowShift <= 0) {
    cli::cli_abort("{.arg windowShift} must be a single positive number (ms).")
  }

  listOfFiles <- fast_strip_file_protocol(listOfFiles)
  listOfFiles <- normalizePath(path.expand(listOfFiles), mustWork = FALSE)

  files_exist <- file.exists(listOfFiles)
  if (!all(files_exist)) {
    missing_files <- listOfFiles[!files_exist]
    cli::cli_abort(c(
      "!" = "Some files do not exist:",
      "x" = "{.file {fast_basename(missing_files)}}"
    ))
  }

  n_files <- length(listOfFiles)

  beginTime <- if (is.null(beginTime)) 0.0 else beginTime
  endTime <- if (is.null(endTime)) 0.0 else endTime
  if (length(beginTime) == 1) beginTime <- rep(beginTime, n_files)
  if (length(endTime) == 1) endTime <- rep(endTime, n_files)

  makeOutputDirectory(outputDirectory, FALSE, "trk_pitch_srh")

  if (verbose) format_apply_msg("trk_pitch_srh", n_files, beginTime, endTime)

  results <- vector("list", n_files)

  if (verbose && n_files > 1) {
    cli::cli_progress_bar(
      "Processing files",
      total = n_files,
      format = "{cli::pb_spin} {cli::pb_current}/{cli::pb_total} | ETA: {cli::pb_eta}"
    )
  }

  for (i in seq_len(n_files)) {
    file_path <- listOfFiles[i]

    # One bad file (unreadable, < 100 ms, empty window) must not stop the batch.
    results[i] <- list(tryCatch({
      w <- .cvp_load_wave(file_path, beginTime[i], endTime[i], fn = "trk_pitch_srh")
      srh <- .cvp_call(
        covarepr::cvp_pitch_srh(w$x, w$fs, f0min = minF, f0max = maxF, hopsize = windowShift),
        fn = "trk_pitch_srh", file = file_path, fs = w$fs
      )
      n_frames <- length(srh$F0s)
      if (n_frames == 0L) {
        cli::cli_abort("SRH returned no frames.")
      }
      if (!any(srh$VUVDecisions == 1, na.rm = TRUE)) {
        cli::cli_warn("{.fn trk_pitch_srh}: no voiced frames in {.file {basename(file_path)}}.")
      }
      out_obj <- list(
        f0  = matrix(as.numeric(srh$F0s) * as.numeric(srh$VUVDecisions), ncol = 1),
        vad = matrix(as.numeric(srh$VUVDecisions), ncol = 1),
        srh = matrix(as.numeric(srh$SRHVal), ncol = 1)
      )
      attr(out_obj, "trackFormats") <- rep("REAL64", 3L)
      attr(out_obj, "sampleRate")   <- 1000 / windowShift
      attr(out_obj, "origFreq")     <- as.numeric(w$fs)
      attr(out_obj, "startTime")    <- as.numeric(beginTime[i]) + as.numeric(srh$time[1])
      attr(out_obj, "startRecord")  <- 1L
      attr(out_obj, "endRecord")    <- as.integer(n_frames)
      attr(out_obj, "fileInfo")     <- c(20L, 2L)
      class(out_obj) <- "AsspDataObj"

      if (toFile) {
        out_file <- generate_output_path(file_path, explicitExt, outputDirectory)
        write_ssff(out_obj, out_file)
        TRUE
      } else {
        out_obj
      }
    }, error = function(e) {
      cli::cli_warn(c("{.fn trk_pitch_srh}: {.file {basename(file_path)}} skipped.",
                      "x" = "{conditionMessage(e)}"))
      if (toFile) FALSE else NULL
    }))

    if (verbose && n_files > 1) {
      cli::cli_progress_update()
    }
  }

  if (verbose && n_files > 1) {
    cli::cli_progress_done()
  }

  if (toFile) {
    n_success <- sum(unlist(results), na.rm = TRUE)
    if (verbose) {
      cli::cli_inform("Successfully processed {n_success} of {n_files} file{?s}")
    }
    return(invisible(n_success))
  }
  # Failed files stay as NULL entries so positions match listOfFiles.
  if (n_files == 1) results[[1]] else results
}

attr(trk_pitch_srh, "ext") <- "srh"
attr(trk_pitch_srh, "tracks") <- c("f0", "vad", "srh")
attr(trk_pitch_srh, "outputType") <- "SSFF"
attr(trk_pitch_srh, "nativeFiletypes") <- c("wav", "flac", "mp3", "mp4", "mkv", "avi")
attr(trk_pitch_srh, "suggestCaching") <- FALSE
