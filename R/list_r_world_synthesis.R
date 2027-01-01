#' WORLD Vocoder Resynthesis (via worldr)
#'
#' Analyses an audio file with WORLD and synthesises it again using
#' [worldr::harvest()], [worldr::cheaptrick()], [worldr::d4c()] and
#' [worldr::synthesis()], or their Requiem counterparts
#' ([worldr::d4c_requiem()], [worldr::synthesis_requiem()]) when
#' `requiem = TRUE`. This exposes the WORLD vocoder in \pkg{worldr} without
#' duplicating its analysis stages here. Use `f0_scale` to shift the pitch
#' contour before synthesis (e.g. 1.5 raises it by a fifth).
#'
#' When `toFile = TRUE`, the synthesised waveform is written as an audio file
#' through [av::write_audio_bin()] (WAV by default) and its path is returned.
#' Samples are clipped to [-1, 1] before writing; without `toFile` the samples
#' are returned as a numeric vector.
#'
#' @param listOfFiles Character vector of audio file paths.
#' @param beginTime Numeric. Start of analysis window in seconds. Default 0.
#' @param endTime Numeric. End of analysis window in seconds. Default 0 (end of file).
#' @param windowShift Numeric. Frame shift in milliseconds. Default 5.
#' @param minF Numeric. Lowest F0 for the internal Harvest pass and for the
#'   CheapTrick/D4C FFT size. Default 71.
#' @param maxF Numeric. Highest F0 for the internal Harvest pass. Default 800.
#' @param q1 Numeric. CheapTrick spectral recovery parameter. Default -0.15.
#' @param threshold Numeric. D4C voicing/aperiodicity clipping threshold, 0-1.
#'   Default 0.85.
#' @param f0_scale Numeric. Factor applied to the F0 contour before synthesis.
#'   Default 1 (unchanged pitch). Must be positive.
#' @param requiem Logical. Use [worldr::d4c_requiem()] and
#'   [worldr::synthesis_requiem()] instead of the standard D4C and synthesis
#'   path. Default `FALSE`.
#' @param seeds Optional seeds from [worldr::get_seeds_signals()], passed to
#'   [worldr::synthesis_requiem()]. Only valid with `requiem = TRUE`; `NULL`
#'   lets worldr create seeds for each recording. Default `NULL`.
#' @param toFile Logical. Write an audio file for each input and return its
#'   path (invisibly); if `FALSE` return the synthesised samples and metadata.
#'   Default `FALSE`.
#' @param explicitExt Character. Output extension when `toFile = TRUE`. Default
#'   `"wav"`.
#' @param outputDirectory Character. Output directory; `NULL` writes beside the input.
#' @param verbose Logical. Show progress. Default `TRUE`.
#' @param parallel Logical. Use parallel processing for multiple files. `NULL`
#'   enables it automatically for two or more files.
#' @param n_cores Integer. Number of cores; `NULL` uses `detectCores() - 1`.
#' @return If `toFile = FALSE`, for one file a list with `samples` (numeric
#'   vector), `fs` (sampling frequency in Hz), `method` (`"world"` or
#'   `"requiem"`), `f0_scale`, and `n_samples`; for several files a named list
#'   of such lists. If `toFile = TRUE`, invisibly the output path (or vector of
#'   paths).
#' @export
#' @examples
#' wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
#' \donttest{
#' res <- lst_world_synthesis(wav, verbose = FALSE)
#' str(res, max.level = 1)
#' res <- lst_world_synthesis(wav, requiem = TRUE, f0_scale = 1.5,
#'                            verbose = FALSE)
#' }
lst_world_synthesis <- function(listOfFiles,
                                beginTime = 0.0,
                                endTime = 0.0,
                                windowShift = 5.0,
                                minF = 71.0,
                                maxF = 800.0,
                                q1 = -0.15,
                                threshold = 0.85,
                                f0_scale = 1.0,
                                requiem = FALSE,
                                seeds = NULL,
                                toFile = FALSE,
                                explicitExt = "wav",
                                outputDirectory = NULL,
                                verbose = TRUE,
                                parallel = NULL,
                                n_cores = NULL) {
  .require_worldr("lst_world_synthesis")

  if (!is.numeric(f0_scale) || length(f0_scale) != 1L ||
      !is.finite(f0_scale) || f0_scale <= 0) {
    cli::cli_abort("{.arg f0_scale} must be a single positive number.")
  }
  if (!is.null(seeds) && !isTRUE(requiem)) {
    cli::cli_abort("{.arg seeds} is only used with {.code requiem = TRUE}.")
  }

  if (is.null(listOfFiles) || length(listOfFiles) == 0) {
    cli::cli_abort("No input files specified in {.arg listOfFiles}")
  }

  listOfFiles <- fast_strip_file_protocol(listOfFiles)
  listOfFiles <- normalizePath(path.expand(listOfFiles), mustWork = FALSE)
  validate_file_paths(listOfFiles, function_name = "lst_world_synthesis")

  n_files <- length(listOfFiles)
  beginTime <- if (is.null(beginTime)) 0.0 else beginTime
  endTime <- if (is.null(endTime)) 0.0 else endTime
  if (length(beginTime) == 1) beginTime <- rep(beginTime, n_files)
  if (length(endTime) == 1) endTime <- rep(endTime, n_files)

  makeOutputDirectory(outputDirectory, FALSE, "lst_world_synthesis")
  if (verbose) format_apply_msg("lst_world_synthesis", n_files, beginTime, endTime)

  process_single_file <- function(i) {
    file_path <- listOfFiles[i]
    bt <- beginTime[i]
    et <- endTime[i]

    tryCatch({
      w <- .load_wave_exact(file_path, begin = bt, end = et,
                            fn = "lst_world_synthesis")
      source <- worldr::harvest(w$x, w$fs, f0_floor = minF, f0_ceil = maxF,
                                frame_period = windowShift)
      fft_size <- .resolve_worldr_fft_size(w$fs, minF)
      spectrum <- worldr::cheaptrick(w$x, w$fs, source, q1 = q1,
                                     fft_size = fft_size)

      if (requiem) {
        source <- worldr::d4c_requiem(w$x, w$fs, source, threshold = threshold)
        if (f0_scale != 1) source$f0 <- source$f0 * f0_scale
        samples <- if (is.null(seeds)) {
          worldr::synthesis_requiem(source, spectrum)
        } else {
          worldr::synthesis_requiem(source, spectrum, seeds = seeds)
        }
      } else {
        source <- worldr::d4c(w$x, w$fs, source, threshold = threshold,
                              fft_size = fft_size)
        if (f0_scale != 1) source$f0 <- source$f0 * f0_scale
        samples <- worldr::synthesis(source, spectrum)
      }

      samples <- as.numeric(samples)
      if (toFile) {
        out_file <- generate_output_path(file_path, explicitExt, outputDirectory)
        pcm <- as.integer(round(pmin(pmax(samples, -1), 1) * 2147483647))
        av::write_audio_bin(pcm, pcm_channels = 1L, pcm_format = "s32le",
                            output = out_file, sample_rate = w$fs)
        out_file
      } else {
        list(samples = samples,
             fs = as.numeric(w$fs),
             method = if (requiem) "requiem" else "world",
             f0_scale = f0_scale,
             n_samples = length(samples))
      }
    }, error = function(e) {
      cli::cli_warn("Error processing {.file {basename(file_path)}}: {conditionMessage(e)}")
      NULL
    })
  }

  results <- run_parallel_files(
    n_files = n_files,
    process_single_file = process_single_file,
    parallel = parallel,
    n_cores = n_cores,
    verbose = verbose,
    export_vars = c("listOfFiles", "beginTime", "endTime", "windowShift",
                    "minF", "maxF", "q1", "threshold", "f0_scale", "requiem",
                    "seeds", "toFile", "explicitExt", "outputDirectory"),
    export_env = environment()
  )

  if (toFile) {
    paths <- unlist(results, use.names = FALSE)
    if (verbose) {
      cli::cli_inform("Successfully synthesised {length(paths)} of {n_files} file{?s}")
    }
    if (n_files == 1) return(invisible(paths[1]))
    return(invisible(paths))
  }

  names(results) <- basename(listOfFiles)
  if (n_files == 1) results[[1]] else results
}
