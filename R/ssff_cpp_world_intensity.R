#' WORLD Intensity Contour (via worldr)
#'
#' Computes the WORLD spectral-envelope intensity contour through
#' [worldr::harvest()] and [worldr::envelope_power()]. The envelope is
#' CheapTrick's power spectrum summed over frequency and divided by the largest
#' envelope value in the recording, so the result is relative to the recording
#' (not calibrated dB SPL, and not comparable across recordings). With
#' `dB = TRUE` (the default) the track is `10 * log10()` of that relative power,
#' matching Voxit's intensity contour; with `dB = FALSE` it is the linear
#' relative power returned by [worldr::envelope_power()]. For Praat's calibrated
#' dB SPL contour use [trk_intensity()].
#'
#' @param listOfFiles Character vector of audio file paths.
#' @param beginTime Numeric. Start of analysis window in seconds. Default 0.
#' @param endTime Numeric. End of analysis window in seconds. Default 0 (end of file).
#' @param windowShift Numeric. Frame shift in milliseconds. Default 5.
#' @param minF Numeric. Lowest F0 for the internal Harvest pass. Default 71.
#' @param maxF Numeric. Highest F0 for the internal Harvest pass. Default 800.
#' @param q1 Numeric. Spectral recovery parameter. Default -0.15.
#' @param f0_floor Numeric. Lower F0 bound used to choose the FFT size. Default
#'   71; `NULL` uses worldr's default.
#' @param fft_size Numeric. Explicit even FFT size. Overrides `f0_floor`. Must
#'   match the size used by [trk_cheap_trick()] when the two outputs will be
#'   used together. Default `NULL`.
#' @param dB Logical. Return `10 * log10()` relative power instead of linear
#'   relative power. Default `TRUE`.
#' @param toFile Logical. If `TRUE`, write SSFF output files and return the count
#'   written invisibly. If `FALSE`, return an `AsspDataObj`. Default `FALSE`.
#' @param explicitExt Character. Output extension. Default `"wint"`.
#' @param outputDirectory Character. Output directory; `NULL` writes beside the input.
#' @param verbose Logical. Show progress. Default `TRUE`.
#' @param parallel Logical. Use parallel processing for multiple files. `NULL`
#'   enables it automatically for two or more files.
#' @param n_cores Integer. Number of cores; `NULL` uses `detectCores() - 1`.
#' @return If `toFile = FALSE`, an `AsspDataObj` with an `intensity` track
#'   (REAL32, dB relative to the recording's maximum envelope power when
#'   `dB = TRUE`, otherwise linear relative power), or a list for multiple files.
#'   Frame rate is `1000 / windowShift` Hz. If `toFile = TRUE`, the number of
#'   files written.
#' @export
#' @examples
#' wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
#' \donttest{
#' i <- trk_intensity_world(wav, toFile = FALSE, verbose = FALSE)
#' head(as.data.frame(i))
#' }
trk_intensity_world <- function(listOfFiles,
                                beginTime = 0.0,
                                endTime = 0.0,
                                windowShift = 5.0,
                                minF = 71.0,
                                maxF = 800.0,
                                q1 = -0.15,
                                f0_floor = 71.0,
                                fft_size = NULL,
                                dB = TRUE,
                                toFile = FALSE,
                                explicitExt = "wint",
                                outputDirectory = NULL,
                                verbose = TRUE,
                                parallel = NULL,
                                n_cores = NULL) {
  .require_worldr("trk_intensity_world")

  if (!is.null(fft_size)) {
    fft_size <- .resolve_worldr_fft_size(NULL, NULL, fft_size)
  }

  if (is.null(listOfFiles) || length(listOfFiles) == 0) {
    cli::cli_abort("No input files specified in {.arg listOfFiles}")
  }

  listOfFiles <- fast_strip_file_protocol(listOfFiles)
  listOfFiles <- normalizePath(path.expand(listOfFiles), mustWork = FALSE)
  validate_file_paths(listOfFiles, function_name = "trk_intensity_world")

  n_files <- length(listOfFiles)
  beginTime <- if (is.null(beginTime)) 0.0 else beginTime
  endTime <- if (is.null(endTime)) 0.0 else endTime
  if (length(beginTime) == 1) beginTime <- rep(beginTime, n_files)
  if (length(endTime) == 1) endTime <- rep(endTime, n_files)

  makeOutputDirectory(outputDirectory, FALSE, "trk_intensity_world")
  if (verbose) format_apply_msg("trk_intensity_world", n_files, beginTime, endTime)

  process_single_file <- function(i) {
    file_path <- listOfFiles[i]
    bt <- beginTime[i]
    et <- endTime[i]

    tryCatch({
      w <- .load_wave_exact(file_path, begin = bt, end = et, fn = "trk_intensity_world")
      source <- worldr::harvest(w$x, w$fs, f0_floor = minF, f0_ceil = maxF,
                                frame_period = windowShift)
      fft_size_use <- .resolve_worldr_fft_size(w$fs, f0_floor, fft_size)
      power <- worldr::envelope_power(w$x, w$fs, source, q1 = q1,
                                      fft_size = fft_size_use)
      values <- if (isTRUE(dB)) 10 * log10(power) else power
      out_obj <- new_asspdataobj(
        tracks = list(intensity = matrix(as.numeric(values), ncol = 1L)),
        sampleRate = 1000.0 / windowShift,
        trackFormats = "REAL32",
        endRecord = length(values),
        origFreq = as.numeric(w$fs),
        fileInfo = c(20L, 2L)
      )
      if (!is.null(fft_size_use)) attr(out_obj, "fft_size") <- fft_size_use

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
                    "minF", "maxF", "q1", "f0_floor", "fft_size", "dB",
                    "toFile", "explicitExt", "outputDirectory"),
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

attr(trk_intensity_world, "ext") <- "wint"
attr(trk_intensity_world, "tracks") <- "intensity"
attr(trk_intensity_world, "outputType") <- "SSFF"
attr(trk_intensity_world, "nativeFiletypes") <- c("wav", "flac", "mp3", "mp4", "mkv", "avi")
attr(trk_intensity_world, "suggestCaching") <- FALSE
