#' DIO Pitch Tracking (WORLD, via worldr)
#'
#' Extracts F0 using the DIO algorithm from the WORLD vocoder through
#' [worldr::dio()]. DIO is the low-cost WORLD F0 estimator. Set
#' `stonemask = TRUE` to refine its contour with [worldr::stonemask()]. All
#' formats supported by \pkg{av} are accepted; audio is decoded at full
#' resolution without int16 quantisation.
#'
#' @param listOfFiles Character vector of audio file paths.
#' @param beginTime Numeric. Start of analysis window in seconds. Default 0.
#' @param endTime Numeric. End of analysis window in seconds. Default 0 (end of file).
#' @param windowShift Numeric. Frame shift in milliseconds (default 10).
#' @param minF Numeric. Lowest F0 to look for in Hz (default 60).
#' @param maxF Numeric. Highest F0 to look for in Hz (default 400).
#' @param allowed_range Numeric. Largest relative F0 change allowed between
#'   frames; 0.1 is 10 percent. Default 0.1.
#' @param stonemask Logical. Refine F0 with [worldr::stonemask()]. Default `FALSE`.
#' @param toFile Logical. If `TRUE`, write SSFF output files and return the count
#'   written invisibly. If `FALSE`, return an `AsspDataObj` (or a list for
#'   several files). Default `FALSE`.
#' @param explicitExt Character. Output extension. Default `"f0"`.
#' @param outputDirectory Character. Output directory; `NULL` writes beside the input.
#' @param verbose Logical. Show progress. Default `TRUE`.
#' @param parallel Logical. Use parallel processing for multiple files. `NULL`
#'   enables it automatically for two or more files.
#' @param n_cores Integer. Number of cores; `NULL` uses `detectCores() - 1`.
#' @param include_voicing Logical. Add a `voicing` track (1 voiced, 0 unvoiced)
#'   from `worldr::dio()`'s `vuv`. Default `TRUE`; set `FALSE` for the single
#'   `f0` track.
#' @param channels_in_octave Numeric. Number of DIO low-pass filters per octave.
#'   Default 2.
#' @param target_fs Numeric. Sampling frequency in Hz DIO decimates to. Default
#'   4000.
#' @return If `toFile = FALSE`, an `AsspDataObj` with an `f0` track (Hz, 0 for
#'   unvoiced frames) and, when `include_voicing = TRUE`, a `voicing` track
#'   (1 voiced, 0 unvoiced); or a list of them for multiple files. Frame rate is
#'   `1000 / windowShift` Hz. If `toFile = TRUE`, the number of files written.
#' @export
#' @examples
#' wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
#' \donttest{
#' f0 <- trk_pitch_dio(wav, toFile = FALSE, verbose = FALSE)
#' head(as.data.frame(f0))
#' trk_pitch_dio(wav, minF = 80, maxF = 350, stonemask = TRUE,
#'               toFile = FALSE, verbose = FALSE)
#' }
trk_pitch_dio <- function(listOfFiles,
                          beginTime = 0.0,
                          endTime = 0.0,
                          windowShift = 10.0,
                          minF = 60.0,
                          maxF = 400.0,
                          allowed_range = 0.1,
                          stonemask = FALSE,
                          toFile = FALSE,
                          explicitExt = "f0",
                          outputDirectory = NULL,
                          verbose = TRUE,
                          parallel = NULL,
                          n_cores = NULL,
                          include_voicing = TRUE,
                          channels_in_octave = 2.0,
                          target_fs = 4000.0) {
  .require_worldr("trk_pitch_dio")

  if (is.null(listOfFiles) || length(listOfFiles) == 0) {
    cli::cli_abort("No input files specified in {.arg listOfFiles}")
  }

  listOfFiles <- fast_strip_file_protocol(listOfFiles)
  listOfFiles <- normalizePath(path.expand(listOfFiles), mustWork = FALSE)
  validate_file_paths(listOfFiles, function_name = "trk_pitch_dio")

  n_files <- length(listOfFiles)
  beginTime <- if (is.null(beginTime)) 0.0 else beginTime
  endTime <- if (is.null(endTime)) 0.0 else endTime
  if (length(beginTime) == 1) beginTime <- rep(beginTime, n_files)
  if (length(endTime) == 1) endTime <- rep(endTime, n_files)

  makeOutputDirectory(outputDirectory, FALSE, "trk_pitch_dio")
  if (verbose) format_apply_msg("trk_pitch_dio", n_files, beginTime, endTime)

  process_single_file <- function(i) {
    file_path <- listOfFiles[i]
    bt <- beginTime[i]
    et <- endTime[i]

    tryCatch({
      w <- .load_wave_exact(file_path, begin = bt, end = et, fn = "trk_pitch_dio")
      res <- worldr::dio(w$x, w$fs, f0_floor = minF, f0_ceil = maxF,
                         frame_period = windowShift, allowed_range = allowed_range,
                         channels_in_octave = channels_in_octave,
                         target_fs = target_fs)
      if (stonemask) res$f0 <- worldr::stonemask(w$x, w$fs, res)
      out_obj <- .worldr_f0_asspobj(
        res$f0, w$fs, windowShift,
        voicing = if (include_voicing) res$vuv else NULL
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
    export_vars = c("listOfFiles", "beginTime", "endTime", "minF", "maxF",
                    "windowShift", "allowed_range", "stonemask", "toFile",
                    "explicitExt", "outputDirectory", "include_voicing",
                    "channels_in_octave", "target_fs"),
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

attr(trk_pitch_dio, "ext") <- "f0"
attr(trk_pitch_dio, "tracks") <- c("f0", "voicing")
attr(trk_pitch_dio, "outputType") <- "SSFF"
attr(trk_pitch_dio, "nativeFiletypes") <- c("wav", "flac", "mp3", "mp4", "mkv", "avi")
attr(trk_pitch_dio, "suggestCaching") <- FALSE
