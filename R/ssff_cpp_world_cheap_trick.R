#' CheapTrick Spectral Envelope Estimation (WORLD, via worldr)
#'
#' Estimates the spectral envelope with CheapTrick from the WORLD vocoder
#' through [worldr::harvest()] and [worldr::cheaptrick()]. The output is an
#' `AsspDataObj` with a multi-column `sp` track (power, `n_frames` by
#' `fft_size / 2 + 1`). The FFT size follows WORLD's formula from `fs` and
#' `f0_floor`; the default `f0_floor = 71` matches worldr's default.
#' All formats supported by \pkg{av} are accepted; audio is decoded at full
#' resolution without int16 quantisation.
#'
#' @param listOfFiles Character vector of audio file paths.
#' @param beginTime Numeric. Start of analysis window in seconds. Default 0.
#' @param endTime Numeric. End of analysis window in seconds. Default 0 (end of file).
#' @param windowShift Numeric. Frame shift in milliseconds. Default 5.
#' @param minF Numeric. Lowest F0 for the internal Harvest pass. Default 60.
#' @param maxF Numeric. Highest F0 for the internal Harvest pass. Default 400.
#' @param q1 Numeric. Spectral recovery parameter. Default -0.15.
#' @param f0_floor Numeric. Lower F0 bound used to choose the FFT size. Default
#'   71; `NULL` uses worldr's default. For example, 16 kHz audio with 71 Hz
#'   gives `fft_size = 1024` and 513 spectral coefficients.
#' @param toFile Logical. If `TRUE`, write SSFF output files and return the count
#'   written invisibly. If `FALSE`, return an `AsspDataObj`. Default `FALSE`.
#' @param explicitExt Character. Output extension. Default `"sp"`.
#' @param outputDirectory Character. Output directory; `NULL` writes beside the input.
#' @param verbose Logical. Show progress. Default `TRUE`.
#' @param parallel Logical. Use parallel processing for multiple files. `NULL`
#'   enables it automatically for two or more files.
#' @param n_cores Integer. Number of cores; `NULL` uses `detectCores() - 1`.
#' @return If `toFile = FALSE`, an `AsspDataObj` with an `sp` track (frames by
#'   `fft_size / 2 + 1`), or a list for multiple files. Frame rate is
#'   `1000 / windowShift` Hz. If `toFile = TRUE`, the number of files written.
#' @export
#' @examples
#' wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
#' \donttest{
#' sp <- trk_cheap_trick(wav, toFile = FALSE, verbose = FALSE)
#' dim(sp$sp)
#' }
trk_cheap_trick <- function(listOfFiles,
                            beginTime = 0.0,
                            endTime = 0.0,
                            windowShift = 5.0,
                            minF = 60.0,
                            maxF = 400.0,
                            q1 = -0.15,
                            f0_floor = 71.0,
                            toFile = FALSE,
                            explicitExt = "sp",
                            outputDirectory = NULL,
                            verbose = TRUE,
                            parallel = NULL,
                            n_cores = NULL) {
  .require_worldr("trk_cheap_trick")

  if (is.null(listOfFiles) || length(listOfFiles) == 0) {
    cli::cli_abort("No input files specified in {.arg listOfFiles}")
  }

  listOfFiles <- fast_strip_file_protocol(listOfFiles)
  listOfFiles <- normalizePath(path.expand(listOfFiles), mustWork = FALSE)
  validate_file_paths(listOfFiles, function_name = "trk_cheap_trick")

  n_files <- length(listOfFiles)
  beginTime <- if (is.null(beginTime)) 0.0 else beginTime
  endTime <- if (is.null(endTime)) 0.0 else endTime
  if (length(beginTime) == 1) beginTime <- rep(beginTime, n_files)
  if (length(endTime) == 1) endTime <- rep(endTime, n_files)

  makeOutputDirectory(outputDirectory, FALSE, "trk_cheap_trick")
  if (verbose) format_apply_msg("trk_cheap_trick", n_files, beginTime, endTime)

  process_single_file <- function(i) {
    file_path <- listOfFiles[i]
    bt <- beginTime[i]
    et <- endTime[i]

    tryCatch({
      w <- .load_wave_exact(file_path, begin = bt, end = et, fn = "trk_cheap_trick")
      source <- worldr::harvest(w$x, w$fs, f0_floor = minF, f0_ceil = maxF,
                                frame_period = windowShift)
      fft_size <- if (is.null(f0_floor)) NULL else as.integer(.worldr_fft_size(w$fs, f0_floor))
      ct <- worldr::cheaptrick(w$x, w$fs, source, q1 = q1, fft_size = fft_size)
      out_obj <- create_spectrogram_asspobj(
        list(spectrogram = t(ct$spectrogram),
             sample_rate = w$fs,
             n_frames = length(source$f0),
             fft_size = if (is.null(fft_size)) 2L * (nrow(ct$spectrogram) - 1L) else fft_size),
        windowShift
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
    export_vars = c("listOfFiles", "beginTime", "endTime", "windowShift",
                    "minF", "maxF", "q1", "f0_floor", "toFile", "explicitExt",
                    "outputDirectory"),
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

attr(trk_cheap_trick, "ext") <- "sp"
attr(trk_cheap_trick, "tracks") <- c("sp")
attr(trk_cheap_trick, "outputType") <- "SSFF"
attr(trk_cheap_trick, "nativeFiletypes") <- c("wav", "flac", "mp3", "mp4", "mkv", "avi")
attr(trk_cheap_trick, "suggestCaching") <- FALSE
