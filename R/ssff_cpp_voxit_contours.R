#' Voxit contour tracks (via voxitr)
#'
#' Exposes the frame-aligned contours from [voxitr::voxit_prep()] as tracks in
#' an `AsspDataObj`: SAcC F0 and voicing (`f0`, `vuv`), WORLD Harvest F0 and
#' voicing (`f0_world`, `vuv_world`), and the WORLD spectral-envelope intensity
#' in dB relative to the recording's maximum (`intensity`, equal to Voxit's
#' `Intensity` contour). When `include_sps = TRUE` (default) the Voxit speech /
#' pause indicator is added as `sps` (1 speech, 0 pause). When
#' `spect_keep = TRUE` the CheapTrick power spectrogram and D4C aperiodicity are
#' added as `spectrogram` and `aperiodicity`. Frames are 5 ms apart (200 Hz).
#'
#' @param listOfFiles Character vector of audio file paths.
#' @param beginTime Numeric. Start of analysis window in seconds. Default 0.
#' @param endTime Numeric. End of analysis window in seconds. Default 0 (end of file).
#' @param include_sps Logical. Add the `sps` speech/pause contour from
#'   [voxitr::voxit_analysis()] with `lenient = TRUE`. If Voxit cannot derive it
#'   (a recording without voicing), a warning is issued and the other tracks are
#'   still returned. Default `TRUE`.
#' @param spect_keep Logical. Add the `spectrogram` and `aperiodicity` tracks
#'   returned by [voxitr::voxit_prep()] with `spect_keep = TRUE`. Default `FALSE`.
#' @param sacc_resynth Logical. Passed to [voxitr::voxit_prep()]: replace the
#'   WORLD F0 in voiced SAcC frames with SAcC's F0 before returning
#'   `f0_world`/`vuv_world`. Default `FALSE`.
#' @param toFile Logical. If `TRUE`, write SSFF output files and return the count
#'   written invisibly. If `FALSE`, return an `AsspDataObj`. Default `FALSE`.
#' @param explicitExt Character. Output extension. Default `"vxc"`.
#' @param outputDirectory Character. Output directory; `NULL` writes beside the input.
#' @param verbose Logical. Show progress. Default `TRUE`.
#' @param parallel Logical. Use parallel processing for multiple files. `NULL`
#'   enables it automatically for two or more files.
#' @param n_cores Integer. Number of cores; `NULL` uses `detectCores() - 1`.
#' @return If `toFile = FALSE`, an `AsspDataObj` with tracks `f0`, `f0_world`,
#'   `vuv`, `vuv_world`, `intensity`, optionally `sps`, and with
#'   `spect_keep = TRUE` also `spectrogram` and `aperiodicity`; or a list for
#'   multiple files. Frame rate is 200 Hz. If `toFile = TRUE`, the number of
#'   files written.
#' @export
#' @examples
#' wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
#' \donttest{
#' c <- trk_voxit_contours(wav, toFile = FALSE, verbose = FALSE)
#' head(as.data.frame(c))
#' }
trk_voxit_contours <- function(listOfFiles,
                               beginTime = 0.0,
                               endTime = 0.0,
                               include_sps = TRUE,
                               spect_keep = FALSE,
                               sacc_resynth = FALSE,
                               toFile = FALSE,
                               explicitExt = "vxc",
                               outputDirectory = NULL,
                               verbose = TRUE,
                               parallel = NULL,
                               n_cores = NULL) {
  .require_voxitr("trk_voxit_contours")

  if (is.null(listOfFiles) || length(listOfFiles) == 0) {
    cli::cli_abort("No input files specified in {.arg listOfFiles}")
  }

  listOfFiles <- fast_strip_file_protocol(listOfFiles)
  listOfFiles <- normalizePath(path.expand(listOfFiles), mustWork = FALSE)
  validate_file_paths(listOfFiles, function_name = "trk_voxit_contours")

  n_files <- length(listOfFiles)
  beginTime <- if (is.null(beginTime)) 0.0 else beginTime
  endTime <- if (is.null(endTime)) 0.0 else endTime
  if (length(beginTime) == 1) beginTime <- rep(beginTime, n_files)
  if (length(endTime) == 1) endTime <- rep(endTime, n_files)

  makeOutputDirectory(outputDirectory, FALSE, "trk_voxit_contours")
  if (verbose) format_apply_msg("trk_voxit_contours", n_files, beginTime, endTime)

  process_single_file <- function(i) {
    file_path <- listOfFiles[i]
    bt <- beginTime[i]
    et <- endTime[i]

    tryCatch({
      w <- .load_wave_exact(file_path, begin = bt, end = et, fn = "trk_voxit_contours")
      s <- voxitr::voxit_prep(w$x, w$fs, spect_keep = spect_keep,
                              sacc_resynth = sacc_resynth)
      t <- as.numeric(s$f0_parameter$temporal_positions)
      frame_rate <- if (length(t) > 1L) 1 / stats::median(diff(t)) else 200.0

      tracks <- list(
        f0 = matrix(as.numeric(s$SAcC$f0), ncol = 1L),
        f0_world = matrix(as.numeric(s$f0_parameter$f0), ncol = 1L),
        vuv = matrix(as.numeric(s$SAcC$vuv), ncol = 1L),
        vuv_world = matrix(as.numeric(s$f0_parameter$vuv), ncol = 1L),
        intensity = matrix(10 * log10(as.numeric(s$spectrum_parameter$linPower)),
                           ncol = 1L)
      )

      if (include_sps) {
        sps <- tryCatch(
          voxitr::voxit_analysis(s, lenient = TRUE)$sps,
          error = function(e) {
            cli::cli_warn("Could not derive Voxit sps for {.file {basename(file_path)}}: {conditionMessage(e)}")
            NULL
          }
        )
        if (!is.null(sps)) tracks$sps <- matrix(as.numeric(sps), ncol = 1L)
      }

      if (spect_keep) {
        tracks$spectrogram <- t(s$spectrum_parameter$spectrogram)
        tracks$aperiodicity <- t(s$source_parameter$aperiodicity)
      }

      out_obj <- new_asspdataobj(
        tracks = tracks,
        sampleRate = frame_rate,
        trackFormats = rep("REAL32", length(tracks)),
        endRecord = length(t),
        origFreq = as.numeric(w$fs),
        fileInfo = c(20L, 2L)
      )
      if (spect_keep) {
        attr(out_obj, "fft_size") <- 2L * (nrow(s$spectrum_parameter$spectrogram) - 1L)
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
    export_vars = c("listOfFiles", "beginTime", "endTime", "include_sps",
                    "spect_keep", "sacc_resynth", "toFile", "explicitExt",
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

attr(trk_voxit_contours, "ext") <- "vxc"
attr(trk_voxit_contours, "tracks") <- c("f0", "f0_world", "vuv", "vuv_world",
                                        "intensity", "sps")
attr(trk_voxit_contours, "outputType") <- "SSFF"
attr(trk_voxit_contours, "nativeFiletypes") <- c("wav", "flac", "mp3", "mp4", "mkv", "avi")
attr(trk_voxit_contours, "suggestCaching") <- FALSE
