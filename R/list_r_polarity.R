#' Signal polarity detection (RESKEW algorithm)
#'
#' Detects whether a recording is inverted, using the RESKEW method (residual
#' excitation skewness; Drugman 2013) as implemented in the covarepr package,
#' a port of MATLAB COVAREP's `polarity_reskew`. Requires covarepr.
#'
#' @param listOfFiles Vector of file paths (WAV, MP3, MP4, etc.) to analyze
#' @param beginTime Start time in seconds (0 for beginning of file)
#' @param endTime End time in seconds (0 for end of file)
#' @param use_maxlpresidual Logical. Use the max-LP-residual variant of RESKEW. Default FALSE.
#' @param toFile Must be FALSE; scalar output is not written to file (aborts otherwise).
#' @param verbose Show progress messages (default: TRUE)
#'
#' @return
#' Data frame with columns:
#' - `file`: Input file basename
#' - `polarity`: `1L` (correct), `-1L` (inverted), or `NA_integer_` (with a
#'   warning) when no decision is possible (silent or too short input).
#'
#' @details
#' Audio is read at full bit depth (no int16 quantisation), channel 1.
#' Sample rates without a tabulated filter design in covarepr give a warning
#' (once per file and rate): parity with MATLAB COVAREP is not established there.
#' Multiply the signal by the result before glottal analysis.
#'
#' @examples
#' \dontrun{
#' # Single file
#' pol <- lst_polarity("speech.wav")
#' cat("Polarity:", pol$polarity, "\n")
#'
#' # Batch process
#' files <- c("file1.wav", "file2.wav")
#' polarities <- lst_polarity(files)
#' }
#'
#' @usage lst_polarity(
#'   listOfFiles,
#'   beginTime = 0,
#'   endTime = 0,
#'   use_maxlpresidual = FALSE,
#'   toFile = FALSE,
#'   return_jstf = FALSE,
#'   verbose = TRUE
#' )
#' @param return_jstf Logical. Return JsonTrackObj instead of data.frame? Default FALSE. When both toFile and return_jstf are TRUE, the file is written AND the object returned.
#' @export
lst_polarity <- function(listOfFiles,
                         beginTime = 0.0,
                         endTime = 0.0,
                         use_maxlpresidual = FALSE,
                         toFile = FALSE,
                         return_jstf = FALSE,
                         verbose = TRUE) {

  if (toFile) {
    cli::cli_abort("toFile is not supported for lst_polarity (scalar output)")
  }

  .require_covarepr("lst_polarity")
  nFiles <- length(listOfFiles)

  beginTime <- if (is.null(beginTime)) 0.0 else beginTime
  endTime <- if (is.null(endTime)) 0.0 else endTime
  beginTime <- fast_recycle_times(beginTime, nFiles)
  endTime <- fast_recycle_times(endTime, nFiles)

  results <- data.frame(
    file = basename(as.character(listOfFiles)),
    polarity = rep(NA_integer_, nFiles),
    stringsAsFactors = FALSE
  )

  for (idx in seq_len(nFiles)) {
    f <- listOfFiles[[idx]]
    if (verbose) {
      cli::cli_progress_step("Processing {.file {basename(f)}} ({idx}/{nFiles})")
    }
    # One bad file (unreadable, empty window, silent) must not stop the batch.
    pol <- tryCatch({
      w <- .cvp_load_wave(f, beginTime[idx], endTime[idx], fn = "lst_polarity")
      .cvp_call(
        covarepr::cvp_polarity_reskew(w$x, w$fs, use_maxlpresidual = use_maxlpresidual),
        fn = "lst_polarity", file = f, fs = w$fs
      )
    }, error = function(e) {
      cli::cli_warn(c("{.fn lst_polarity}: {.file {basename(f)}} skipped.",
                      "x" = "{conditionMessage(e)}"))
      NA_real_
    })
    if (!isTRUE(pol %in% c(-1, 1))) {
      if (!is.na(pol) || is.nan(pol)) {
        cli::cli_warn("{.fn lst_polarity}: no polarity decision for {.file {basename(f)}} (RESKEW gave {pol}); returning NA.")
      }
      pol <- NA_real_
    }
    results$polarity[idx] <- as.integer(pol)
  }

  if (verbose) {
    cli::cli_progress_done()
  }

  if (return_jstf) {
    results_as_lists <- lapply(seq_len(nFiles), function(i) {
      list(polarity = results$polarity[i])
    })
    jstf_objs <- build_lst_jstf_objects(
      results = results_as_lists, file_paths = listOfFiles,
      beginTime = beginTime, endTime = endTime,
      function_name = "lst_polarity",
      parameters = list(use_maxlpresidual = use_maxlpresidual)
    )
    if (length(jstf_objs) == 1L) return(jstf_objs[[1L]])
    return(jstf_objs)
  }

  results
}
