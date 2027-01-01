#' D4C Aperiodicity Estimation (WORLD, via worldr)
#'
#' Estimates per-frame, per-frequency aperiodicity using D4C from the WORLD
#' vocoder through [worldr::harvest()] and [worldr::d4c()]. Aperiodicity is 0
#' for a purely periodic voice and 1 for a fully aperiodic/noisy signal. The
#' output is an `AsspDataObj` with an `aperiodicity` track (`n_frames` by
#' `fft_size / 2 + 1`). All formats supported by \pkg{av} are accepted; audio
#' is decoded at full resolution without int16 quantisation.
#'
#' @param listOfFiles Character vector of audio file paths.
#' @param beginTime Numeric. Start of analysis window in seconds. Default 0.
#' @param endTime Numeric. End of analysis window in seconds. Default 0 (end of file).
#' @param windowShift Numeric. Frame shift in milliseconds. Default 5.
#' @param minF Numeric. Lowest F0 for the internal Harvest pass. Default 60.
#' @param maxF Numeric. Highest F0 for the internal Harvest pass. Default 400.
#' @param threshold Numeric. D4C voicing/aperiodicity clipping threshold, 0-1.
#'   Default 0.85.
#' @param toFile Logical. If `TRUE`, write SSFF output files and return the count
#'   written invisibly. If `FALSE`, return an `AsspDataObj`. Default `FALSE`.
#' @param explicitExt Character. Output extension. Default `"ap"`.
#' @param outputDirectory Character. Output directory; `NULL` writes beside the input.
#' @param verbose Logical. Show progress. Default `TRUE`.
#' @param parallel Logical. Use parallel processing for multiple files. `NULL`
#'   enables it automatically for two or more files.
#' @param n_cores Integer. Number of cores; `NULL` uses `detectCores() - 1`.
#' @param f0_floor Numeric. Lower F0 bound used to choose the FFT size, matching
#'   [trk_cheap_trick()]. Default 71; `NULL` uses worldr's default.
#' @param fft_size Numeric. Explicit even FFT size for D4C. Overrides
#'   `f0_floor`. Must match the size used by [trk_cheap_trick()] when the two
#'   outputs will be used together. Default `NULL`.
#' @param requiem Logical. Use `worldr::d4c_requiem()` and return a
#'   `band_aperiodicity` track (dB at 0 Hz, each multiple of 3 kHz, and fs/2)
#'   instead of the full `aperiodicity` track. `f0_floor` and `fft_size` are
#'   ignored in this mode. Default `FALSE`.
#' @return If `toFile = FALSE`, an `AsspDataObj` with an `aperiodicity` track
#'   (0-1) when `requiem = FALSE`, or a `band_aperiodicity` track when
#'   `requiem = TRUE`; or a list for multiple files. Frame rate is
#'   `1000 / windowShift` Hz. If `toFile = TRUE`, the number of files written.
#' @export
#' @examples
#' wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
#' \donttest{
#' ap <- trk_d4c(wav, toFile = FALSE, verbose = FALSE)
#' dim(ap$aperiodicity)
#' }
trk_d4c <- function(listOfFiles,
                    beginTime = 0.0,
                    endTime = 0.0,
                    windowShift = 5.0,
                    minF = 60.0,
                    maxF = 400.0,
                    threshold = 0.85,
                    toFile = FALSE,
                    explicitExt = "ap",
                    outputDirectory = NULL,
                    verbose = TRUE,
                    parallel = NULL,
                    n_cores = NULL,
                    f0_floor = 71.0,
                    fft_size = NULL,
                    requiem = FALSE) {
  .require_worldr("trk_d4c")

  if (!is.null(fft_size)) {
    fft_size <- .resolve_worldr_fft_size(NULL, NULL, fft_size)
  }

  if (is.null(listOfFiles) || length(listOfFiles) == 0) {
    cli::cli_abort("No input files specified in {.arg listOfFiles}")
  }

  listOfFiles <- fast_strip_file_protocol(listOfFiles)
  listOfFiles <- normalizePath(path.expand(listOfFiles), mustWork = FALSE)
  validate_file_paths(listOfFiles, function_name = "trk_d4c")

  n_files <- length(listOfFiles)
  beginTime <- if (is.null(beginTime)) 0.0 else beginTime
  endTime <- if (is.null(endTime)) 0.0 else endTime
  if (length(beginTime) == 1) beginTime <- rep(beginTime, n_files)
  if (length(endTime) == 1) endTime <- rep(endTime, n_files)

  makeOutputDirectory(outputDirectory, FALSE, "trk_d4c")
  if (verbose) format_apply_msg("trk_d4c", n_files, beginTime, endTime)

  process_single_file <- function(i) {
    file_path <- listOfFiles[i]
    bt <- beginTime[i]
    et <- endTime[i]

    tryCatch({
      w <- .load_wave_exact(file_path, begin = bt, end = et, fn = "trk_d4c")
      source <- worldr::harvest(w$x, w$fs, f0_floor = minF, f0_ceil = maxF,
                                frame_period = windowShift)
      if (requiem) {
        ap <- worldr::d4c_requiem(w$x, w$fs, source, threshold = threshold)
        out_obj <- new_asspdataobj(
          tracks = list(band_aperiodicity = t(ap$band_aperiodicity)),
          sampleRate = 1000.0 / windowShift,
          trackFormats = "REAL32",
          endRecord = length(source$f0),
          origFreq = as.numeric(w$fs),
          fileInfo = c(20L, 2L)
        )
      } else {
        fft_size_use <- .resolve_worldr_fft_size(w$fs, f0_floor, fft_size)
        ap <- worldr::d4c(w$x, w$fs, source, threshold = threshold,
                          fft_size = fft_size_use)
        out_obj <- create_aperiodicity_asspobj(
          list(aperiodicity = t(ap$aperiodicity),
               sample_rate = w$fs,
               n_frames = length(source$f0)),
          windowShift
        )
      }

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
    export_vars = c("listOfFiles", "beginTime", "endTime", "windowShift",
                    "minF", "maxF", "threshold", "toFile", "explicitExt",
                    "outputDirectory", "f0_floor", "fft_size", "requiem"),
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

attr(trk_d4c, "ext") <- "ap"
attr(trk_d4c, "tracks") <- c("aperiodicity")
attr(trk_d4c, "outputType") <- "SSFF"
attr(trk_d4c, "nativeFiletypes") <- c("wav", "flac", "mp3", "mp4", "mkv", "avi")
attr(trk_d4c, "suggestCaching") <- FALSE
