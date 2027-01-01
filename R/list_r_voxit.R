#' Extract Voxit prosodic complexity measures (via voxitr)
#'
#' Computes the Voxit prosodic measures from audio files through
#' [voxitr::voxit_prep()] and [voxitr::voxit_analysis()]. SAcC supplies pitch
#' and voicing and WORLD supplies the spectral envelope/intensity contour, as
#' in the MATLAB Voxit toolbox. The default result contains the 16 measures
#' written by Voxit; Gentle and Drift measures are added when those files are
#' supplied, and `full = TRUE` returns every scalar measure that
#' `voxitr::voxit_analysis()` produces.
#'
#' @param listOfFiles Character vector of audio file paths.
#' @param alignmentFiles Optional character vector of Gentle alignment CSV
#'   files, one per audio file. Two formats are accepted: the legacy
#'   `word,start,end` table with a header, and Gentle's headerless
#'   `word,aligned,start,end` table. Word-based Voxit measures (WPM and pause
#'   statistics) and the `Complexity*` measures that use Gentle data are added
#'   when this is supplied.
#' @param driftFiles Optional character vector of Drift CSV files, one per
#'   audio file, with a header and the columns `time` and `F0` as written by
#'   the Drift pitch tracker.
#' @param beginTime Numeric. Start of analysis window in seconds (default 0).
#' @param endTime Numeric. End of analysis window in seconds (default 0 = end of file).
#' @param lenient Logical. Passed to [voxitr::voxit_analysis()]. The original
#'   Voxit cannot analyse recordings with a single voiced stretch (such as a
#'   sustained vowel) or no quiet pause; with `lenient = TRUE` the measures
#'   that can be computed are returned instead of an error. Default `FALSE`.
#' @param full Logical. Return all scalar measures from
#'   `voxitr::voxit_analysis()` (including `f0Range`, `IntensityMean`,
#'   `Corrf0Intensity`, Drift and Gentle measures) instead of the 16 Voxit CSV
#'   measures plus Gentle/Drift measures. Default `FALSE`.
#' @param verbose Logical. Show progress and warnings. Default `TRUE`.
#' @param parallel Logical. Use parallel processing for multiple files.
#'   Default `TRUE`.
#' @param n_cores Integer. Number of cores (default: auto-detect).
#' @param toFile Logical. Write JSTF files (default: `FALSE`).
#' @param return_jstf Logical. Return a `JsonTrackObj` instead of a named list.
#'   When both `toFile` and `return_jstf` are `TRUE`, the file is written and
#'   the object is returned.
#' @param explicitExt Character. Output extension (default `"vxt"`).
#' @param outputDirectory Character. Output directory (default: `NULL`, beside
#'   the input file).
#' @return If `toFile = FALSE` and `return_jstf = FALSE`: for one file, a named
#'   list of measures; for several files, a named list with one such list per
#'   file. If `toFile = TRUE`, invisibly the output path (or vector of paths)
#'   unless `return_jstf = TRUE`. If `return_jstf = TRUE`, a `JsonTrackObj`
#'   (or a list of them). A file that cannot be analysed gives a warning and a
#'   list of `NA` measures (or an all-`NA` JSTF slice).
#' @section Breaking change from earlier versions:
#' Earlier versions of `lst_voxit()` computed a separate 20-field feature set
#' using a bundled approximation of Harvest/WORLD and did not use SAcC. This
#' version follows Voxit: field names, values, and the handling of sustained
#' vowels change. `minF` and `maxF` are no longer arguments; Voxit's reference
#' settings (SAcC pitch and WORLD defaults) are used. See `NEWS.md` for the
#' old-to-new field map.
#' @export
#' @examples
#' \dontrun{
#' # Signal-based Voxit measures
#' measures <- lst_voxit("speech.wav")
#' measures[c("f0Mean", "f0Range95percent", "PauseCount", "Dynamism")]
#'
#' # Add Gentle word-level measures
#' measures <- lst_voxit("speech.wav", alignmentFiles = "speech.gentle.csv")
#' measures$wpm
#'
#' # Sustained vowel: use lenient = TRUE
#' f <- system.file("samples", "sustained", "a1.wav", package = "superassp")
#' lst_voxit(f, lenient = TRUE, verbose = FALSE)
#' }
lst_voxit <- function(
  listOfFiles,
  alignmentFiles = NULL,
  driftFiles = NULL,
  beginTime      = 0.0,
  endTime        = 0.0,
  lenient        = FALSE,
  full           = FALSE,
  verbose        = TRUE,
  parallel       = TRUE,
  n_cores        = NULL,
  toFile         = FALSE,
  return_jstf    = FALSE,
  explicitExt    = "vxt",
  outputDirectory = NULL) {
  .require_voxitr("lst_voxit")

  # Validation
  if (is.null(listOfFiles) || length(listOfFiles) == 0) {
    cli::cli_abort("No files provided")
  }

  listOfFiles <- as.vector(listOfFiles)
  n_files <- length(listOfFiles)

  missing <- !file.exists(listOfFiles)
  if (any(missing)) {
    cli::cli_abort(c(
      "x" = "{sum(missing)} file{?s} not found",
      "i" = "First missing: {.file {listOfFiles[which(missing)[1]]}}"
    ))
  }

  has_align <- !is.null(alignmentFiles)
  if (has_align) {
    if (length(alignmentFiles) != n_files) {
      cli::cli_abort("Alignment file count ({length(alignmentFiles)}) != audio file count ({n_files})")
    }
    if (any(!file.exists(alignmentFiles))) {
      cli::cli_abort(c("x" = "{sum(!file.exists(alignmentFiles))} alignment file{?s} not found"))
    }
  }

  has_drift <- !is.null(driftFiles)
  if (has_drift) {
    if (length(driftFiles) != n_files) {
      cli::cli_abort("Drift file count ({length(driftFiles)}) != audio file count ({n_files})")
    }
    if (any(!file.exists(driftFiles))) {
      cli::cli_abort(c("x" = "{sum(!file.exists(driftFiles))} drift file{?s} not found"))
    }
  }

  beginTime <- as.numeric(beginTime)
  endTime <- as.numeric(endTime)
  if (length(beginTime) == 1) beginTime <- rep(beginTime, n_files)
  if (length(endTime) == 1) endTime <- rep(endTime, n_files)
  if (length(beginTime) != n_files || length(endTime) != n_files) {
    cli::cli_abort("{.arg beginTime} and {.arg endTime} must have length 1 or {n_files}.")
  }

  makeOutputDirectory(outputDirectory, FALSE, "lst_voxit")

  process_single_file <- function(i) {
    file_path <- listOfFiles[i]
    bt <- beginTime[i]
    et <- endTime[i]
    align_path <- if (has_align) alignmentFiles[i] else NULL
    drift_path <- if (has_drift) driftFiles[i] else NULL

    tryCatch({
      w <- .load_wave_exact(file_path, begin = bt, end = et, fn = "lst_voxit")
      gentle <- if (!is.null(align_path)) .voxit_read_gentle(align_path) else NULL
      drift <- if (!is.null(drift_path)) .voxit_read_drift(drift_path) else NULL
      gentle <- .voxit_window_gentle(gentle, bt, et)
      drift <- .voxit_window_drift(drift, bt, et)

      s <- withCallingHandlers(
        voxitr::voxit_prep(w$x, w$fs, drift = drift, gentle = gentle),
        warning = function(w) {
          cli::cli_warn("{conditionMessage(w)}")
          invokeRestart("muffleWarning")
        }
      )
      a <- withCallingHandlers(
        voxitr::voxit_analysis(s, lenient = lenient),
        warning = function(w) {
          cli::cli_warn("{conditionMessage(w)}")
          invokeRestart("muffleWarning")
        }
      )
      .voxit_select_measures(a, has_gentle = has_align, has_drift = has_drift, full = full)
    }, error = function(e) {
      cli::cli_warn("Failed {.file {basename(file_path)}}: {conditionMessage(e)}")
      .voxit_na_measures(has_gentle = has_align, has_drift = has_drift, full = full)
    })
  }

  if (n_files == 1) {
    result <- process_single_file(1)
    if (toFile) {
      path <- .voxit_write_jstf(result, listOfFiles[1], beginTime[1], endTime[1],
                                lenient, full,
                                if (has_align) alignmentFiles[1] else NULL,
                                if (has_drift) driftFiles[1] else NULL,
                                explicitExt, outputDirectory)
      if (!return_jstf) return(invisible(path))
    }
    if (return_jstf) {
      return(.voxit_build_jstf(result, listOfFiles[1], beginTime[1], endTime[1],
                               lenient, full,
                               if (has_align) alignmentFiles[1] else NULL,
                               if (has_drift) driftFiles[1] else NULL))
    }
    return(result)
  }

  results <- run_parallel_files(
    n_files = n_files,
    process_single_file = process_single_file,
    parallel = parallel,
    n_cores = n_cores,
    verbose = verbose,
    export_vars = c("listOfFiles", "beginTime", "endTime", "alignmentFiles",
                    "driftFiles", "has_align", "has_drift", "lenient", "full"),
    export_env = environment(),
    progress_label = "Analysing files"
  )
  names(results) <- basename(listOfFiles)

  if (toFile) {
    paths <- vapply(seq_len(n_files), function(i) {
      .voxit_write_jstf(
        results[[i]], listOfFiles[i], beginTime[i], endTime[i], lenient, full,
        if (has_align) alignmentFiles[i] else NULL,
        if (has_drift) driftFiles[i] else NULL,
        explicitExt, outputDirectory
      )
    }, character(1))
    if (!return_jstf) return(invisible(paths))
  }

  if (return_jstf) {
    return(lapply(seq_len(n_files), function(i) {
      .voxit_build_jstf(
        results[[i]], listOfFiles[i], beginTime[i], endTime[i], lenient, full,
        if (has_align) alignmentFiles[i] else NULL,
        if (has_drift) driftFiles[i] else NULL
      )
    }))
  }

  results
}

# ==============================================================================
# Internal helpers
# ==============================================================================

# The measures that Voxit writes to file (voxitAnalysisWrapper.m).
.voxit_csv_measures <- c(
  "f0Mean", "f0Range95percent", "f0Entropy", "f0MeanAbsVelocity", "f0MeanAbsAccel",
  "PauseCount", "PauseRate", "PauseDutyCycle", "MeanPauseDuration", "ComplexityAllPauses",
  "ComplexitySyllables", "ComplexityPhrases", "IntensitySegmentRange95percent",
  "IntensityMeanAbsVelocity", "IntensityMeanAbsAccel", "Dynamism"
)

.voxit_drift_scalar_measures <- c(
  "Driftf0Mean", "Driftf0Range", "Driftf0Range95percent", "Driftf0Kurtosis",
  "Driftf0Entropy", "Driftf0MeanVelocity", "Driftf0MeanAbsVelocity",
  "Driftf0SignMeanVelocity", "Driftf0StdVelocity", "Driftf0SkewnessVelocity",
  "Driftf0MeanAccel", "Driftf0MeanAbsAccel", "Driftf0SignMeanAccel", "Driftf0StdAccel"
)

.voxit_gentle_scalar_measures <- c(
  "wpm", "GentlePauseCount", "GentlePauseRate", "GentlePauseDutyCycle",
  "GentleMeanPauseDuration",
  "GentlePauseCount100", "GentlePauseRate100", "GentlePauseMean100",
  "GentlePauseCount250", "GentlePauseRate250", "GentlePauseMean250",
  "GentlePauseCount500", "GentlePauseRate500", "GentlePauseMean500",
  "GentlePauseCount1000", "GentlePauseRate1000", "GentlePauseMean1000",
  "GentlePauseCount2000", "GentlePauseRate2000", "GentlePauseMean2000",
  "GentleLongSilenceCount", "GentleComplexityAllPauses"
)

.voxit_full_measures <- c(
  "f0Mean", "f0Range", "f0Range95percent", "f0Kurtosis", "f0Entropy",
  "f0MeanVelocity", "f0MeanAbsVelocity", "f0SignMeanVelocity", "f0StdVelocity",
  "f0SkewnessVelocity", "f0MeanAccel", "f0MeanAbsAccel", "f0SignMeanAccel",
  "f0StdAccel",
  .voxit_drift_scalar_measures,
  "PauseCount", "PauseRate", "PauseDutyCycle", "MeanPauseDuration",
  "PauseCount100", "PauseRate100", "PauseMean100",
  "PauseCount250", "PauseRate250", "PauseMean250",
  "PauseCount500", "PauseRate500", "PauseMean500",
  "PauseCount1000", "PauseRate1000", "PauseMean1000",
  "PauseCount2000", "PauseRate2000", "PauseMean2000",
  "LongSilenceCount",
  .voxit_gentle_scalar_measures,
  "IntensityMean", "IntensitySegmentRange95percent",
  "IntensityMeanVelocity", "IntensityMeanAbsVelocity",
  "IntensitySignMeanVelocity", "IntensityStdVelocity",
  "IntensityMeanAccel", "IntensityMeanAbsAccel", "IntensitySignMeanAccel",
  "IntensityStdAccel",
  "ComplexityAllPauses", "ComplexitySyllables", "ComplexityPhrases",
  "Corrf0Intensity", "Corrf0IntensityPvalue", "Dynamism"
)

# Select the scalar measures from a voxit_analysis() result.
.voxit_select_measures <- function(a, has_gentle, has_drift, full = FALSE) {
  scalar <- vapply(a, function(v) is.numeric(v) && length(v) == 1L, logical(1))
  scalar_names <- names(a)[scalar]

  if (full) {
    ord <- c(.voxit_full_measures, setdiff(scalar_names, .voxit_full_measures))
    nms <- ord[ord %in% scalar_names]
  } else {
    nms <- .voxit_csv_measures[.voxit_csv_measures %in% scalar_names]
    if (has_gentle) {
      nms <- c(nms, .voxit_gentle_scalar_measures[
        .voxit_gentle_scalar_measures %in% scalar_names
      ])
    }
    if (has_drift) {
      nms <- c(nms, .voxit_drift_scalar_measures[
        .voxit_drift_scalar_measures %in% scalar_names
      ])
    }
  }

  out <- lapply(nms, function(nm) as.numeric(a[[nm]]))
  names(out) <- nms
  out
}

# All-NA measure list for a file that could not be analysed.
.voxit_na_measures <- function(has_gentle, has_drift, full = FALSE) {
  if (full) {
    nms <- .voxit_full_measures
    if (!has_gentle) nms <- nms[!grepl("^Gentle|^wpm$", nms)]
    if (!has_drift) nms <- nms[!grepl("^Drift", nms)]
  } else {
    nms <- .voxit_csv_measures
    if (has_gentle) nms <- c(nms, .voxit_gentle_scalar_measures)
    if (has_drift) nms <- c(nms, .voxit_drift_scalar_measures)
  }
  stats::setNames(as.list(rep(NA_real_, length(nms))), nms)
}

# Read a Gentle alignment file into the data.frame(start, end) that voxitr expects.
.voxit_read_gentle <- function(path) {
  df <- utils::read.csv(path, header = TRUE, check.names = FALSE,
                        stringsAsFactors = FALSE)
  if (all(c("start", "end") %in% names(df))) {
    if ("word" %in% names(df)) {
      ok <- !is.na(df$start) & !is.na(df$end) & as.character(df$word) != "[noise]"
      df <- df[ok, , drop = FALSE]
    }
    return(data.frame(start = as.numeric(df$start), end = as.numeric(df$end)))
  }

  df <- utils::read.csv(path, header = FALSE, check.names = FALSE,
                        stringsAsFactors = FALSE)
  if (ncol(df) >= 4L) {
    df <- df[, 1:4, drop = FALSE]
    names(df) <- c("word", "aligned", "start", "end")
  } else if (ncol(df) == 3L) {
    names(df) <- c("word", "start", "end")
  } else if (ncol(df) == 2L) {
    names(df) <- c("start", "end")
  } else {
    cli::cli_abort("Alignment file {.file {path}} must have start and end columns.")
  }
  data.frame(start = as.numeric(df$start), end = as.numeric(df$end))
}

# Read a Drift file (first two columns: time and F0).
.voxit_read_drift <- function(path) {
  df <- utils::read.csv(path, header = TRUE, check.names = FALSE,
                        stringsAsFactors = FALSE)
  if (ncol(df) < 2L || !is.numeric(df[[1L]]) || !is.numeric(df[[2L]])) {
    cli::cli_abort("Drift file {.file {path}} must have numeric time and F0 columns.")
  }
  data.frame(time = as.numeric(df[[1L]]), f0 = as.numeric(df[[2L]]))
}

.voxit_window_gentle <- function(g, begin, end) {
  if (is.null(g) || (begin == 0 && end == 0)) return(g)
  g$start <- g$start - begin
  g$end <- g$end - begin
  keep <- (is.na(g$start) | g$start >= 0) &
    (is.na(g$end) | end <= 0 | g$end <= end - begin)
  g[keep, , drop = FALSE]
}

.voxit_window_drift <- function(d, begin, end) {
  if (is.null(d) || (begin == 0 && end == 0)) return(d)
  d <- data.frame(time = d[[1L]] - begin, f0 = d[[2L]])
  keep <- is.finite(d$time) & d$time >= 0 & (end <= 0 | d$time <= end - begin)
  d[keep, , drop = FALSE]
}

.voxit_build_jstf <- function(result, file_path, beginTime, endTime, lenient, full,
                              alignment_path = NULL, drift_path = NULL) {
  audio_info <- media_info(file_path)
  sr <- audio_info$audio$sample_rate
  audio_duration <- audio_info$duration
  create_json_track_obj(
    results = result,
    function_name = "lst_voxit",
    file_path = file_path,
    sample_rate = sr,
    audio_duration = audio_duration,
    beginTime = beginTime,
    endTime = if (endTime > 0) endTime else audio_duration,
    parameters = list(
      lenient = lenient,
      full = full,
      alignment = !is.null(alignment_path),
      drift = !is.null(drift_path)
    )
  )
}

.voxit_write_jstf <- function(result, file_path, beginTime, endTime, lenient, full,
                              alignment_path, drift_path,
                              explicitExt, outputDirectory) {
  obj <- .voxit_build_jstf(result, file_path, beginTime, endTime, lenient, full,
                           alignment_path, drift_path)
  base_name <- tools::file_path_sans_ext(basename(file_path))
  out_dir <- if (is.null(outputDirectory)) dirname(file_path) else outputDirectory
  output_path <- file.path(out_dir, paste0(base_name, ".", explicitExt))
  write_jstf(obj, output_path)
  output_path
}

# Set function attributes
attr(lst_voxit, "module")      <- "voxit"
attr(lst_voxit, "type")        <- "summary"
attr(lst_voxit, "ext")         <- "vxt"
attr(lst_voxit, "outputType")  <- "JSTF"
attr(lst_voxit, "format")      <- "JSON"
