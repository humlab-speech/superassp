#' SAcC Pitch Tracking (via rsacc)
#'
#' Extracts F0 and voicing probability using the SAcC (Subband Autocorrelation
#' Classification) tracker through [rsacc::sacc()]. SAcC is designed to be
#' noise-robust. Frames are 25 ms long and spaced 10 ms apart; frame times in
#' `rsacc::sacc()` are the start of each frame, so add 0.0125 s to align them
#' with the signal. F0 is reported in half-semitone steps between 60 and about
#' 404 Hz, with 0 marking unvoiced frames. All formats supported by \pkg{av}
#' are accepted; audio is decoded at full resolution without int16 quantisation.
#'
#' @param listOfFiles Character vector of audio file paths.
#' @param beginTime Numeric. Start of analysis window in seconds. Default 0.
#' @param endTime Numeric. End of analysis window in seconds. Default 0 (end of file).
#' @param hmm_vp Numeric. Prior weight of "no pitch" relative to a pitch value.
#'   Lower values call more frames voiced. Default 0.1.
#' @param toFile Logical. If `TRUE`, write SSFF output files and return the count
#'   written invisibly. If `FALSE`, return an `AsspDataObj`. Default `FALSE`.
#' @param explicitExt Character. Output extension. Default `"sacc"`.
#' @param outputDirectory Character. Output directory; `NULL` writes beside the input.
#' @param verbose Logical. Show progress. Default `TRUE`.
#' @param parallel Logical. Use parallel processing for multiple files. `NULL`
#'   enables it automatically for two or more files.
#' @param n_cores Integer. Number of cores; `NULL` uses `detectCores() - 1`.
#' @param include_posteriors Logical. Add a `log_posteriors` track (one row per
#'   frame, 68 columns: "no pitch" followed by the 67 pitch classes from low to
#'   high) from `rsacc::sacc()`. Default `FALSE`.
#' @return If `toFile = FALSE`, an `AsspDataObj` with tracks:
#'   \describe{
#'     \item{\code{f0}}{REAL32, fundamental frequency in Hz (0 when unvoiced).}
#'     \item{\code{p_voiced}}{REAL32, voicing probability before the contour search, 0-1.}
#'     \item{\code{log_posteriors}}{REAL32, present only when
#'       `include_posteriors = TRUE`; one row per frame, 68 columns.}
#'   }
#'   Frame rate is 100 Hz. If `toFile = TRUE`, the number of files written.
#' @export
#' @examples
#' wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
#' \donttest{
#' f0 <- trk_pitch_sacc(wav, toFile = FALSE, verbose = FALSE)
#' head(as.data.frame(f0))
#' }
trk_pitch_sacc <- function(listOfFiles,
                           beginTime = 0.0,
                           endTime = 0.0,
                           hmm_vp = 0.1,
                           toFile = FALSE,
                           explicitExt = "sacc",
                           outputDirectory = NULL,
                           verbose = TRUE,
                           parallel = NULL,
                           n_cores = NULL,
                           include_posteriors = FALSE) {
  .require_rsacc("trk_pitch_sacc")

  if (is.null(listOfFiles) || length(listOfFiles) == 0) {
    cli::cli_abort("No input files specified in {.arg listOfFiles}")
  }

  listOfFiles <- fast_strip_file_protocol(listOfFiles)
  listOfFiles <- normalizePath(path.expand(listOfFiles), mustWork = FALSE)
  validate_file_paths(listOfFiles, function_name = "trk_pitch_sacc")

  n_files <- length(listOfFiles)
  beginTime <- if (is.null(beginTime)) 0.0 else beginTime
  endTime <- if (is.null(endTime)) 0.0 else endTime
  if (length(beginTime) == 1) beginTime <- rep(beginTime, n_files)
  if (length(endTime) == 1) endTime <- rep(endTime, n_files)

  makeOutputDirectory(outputDirectory, FALSE, "trk_pitch_sacc")
  if (verbose) format_apply_msg("trk_pitch_sacc", n_files, beginTime, endTime)

  process_single_file <- function(i) {
    file_path <- listOfFiles[i]
    bt <- beginTime[i]
    et <- endTime[i]

    tryCatch({
      w <- .load_wave_exact(file_path, begin = bt, end = et, fn = "trk_pitch_sacc")
      res <- rsacc::sacc(w$x, w$fs, hmm_vp = hmm_vp)
      out_obj <- create_sacc_asspobj(
        res, w$fs, include_posteriors = include_posteriors
      )

      if (toFile) {
        out_file <- generate_output_path(file_path, explicitExt, outputDirectory)
        write.AsspDataObj(out_obj, out_file)
        TRUE
      } else {
        out_obj
      }
    }, error = function(e) {
      cli::cli_warn("Error processing {.file {basename(file_path)}}: {conditionMessage(e)}")
      if (toFile) FALSE else NULL
    })
  }

  results <- run_parallel_files(
    n_files = n_files,
    process_single_file = process_single_file,
    parallel = parallel,
    n_cores = n_cores,
    verbose = verbose,
    export_vars = c("listOfFiles", "beginTime", "endTime", "hmm_vp",
                    "toFile", "explicitExt", "outputDirectory",
                    "include_posteriors"),
    export_env = environment()
  )

  if (toFile) {
    n_success <- sum(unlist(results), na.rm = TRUE)
    if (verbose) cli::cli_inform("Successfully processed {n_success} of {n_files} file{?s}")
    return(invisible(n_success))
  }

  results <- results[!vapply(results, is.null, logical(1))]
  if (length(results) == 1) results[[1]] else results
}

attr(trk_pitch_sacc, "ext") <- "sacc"
attr(trk_pitch_sacc, "tracks") <- c("f0", "p_voiced")
attr(trk_pitch_sacc, "outputType") <- "SSFF"
attr(trk_pitch_sacc, "nativeFiletypes") <- c("wav", "flac", "mp3", "mp4", "mkv", "avi")
attr(trk_pitch_sacc, "suggestCaching") <- FALSE
