#' Extract glottal flow waveform using Iterative Adaptive Inverse Filtering (IAIF)
#'
#' Separates the glottal source from the vocal tract contribution using IAIF
#' \insertCite{Alku1992}{superassp}. Returns the glottal flow and its derivative
#' at the audio sample rate (one value per sample), for voice quality analysis.
#' The computation is done by the \pkg{covarepr} package (a port of MATLAB
#' COVAREP's \code{iaif_gci} and \code{iaif_ola}); it requires covarepr. Audio is
#' read at full bit depth, channel 1, and is not resampled.
#'
#' @param listOfFiles Character vector of input audio file paths.
#' @param beginTime Start time for the extracted portion in seconds. Default 0 (beginning of signal). Note: uses `beginTime`/`endTime` (seconds) matching DSP function conventions, unlike [read_audio()] which uses `begin`/`end`.
#' @param endTime The end time of the section of the sound files that should be analysed (in seconds). Use 0 for end of file.
#' @param method \code{"gci"} (default): IAIF in a two-period window around each
#'   glottal closure instant, as in the COVAREP analysis scripts. \code{"ola"}:
#'   IAIF in fixed 25 ms frames shifted by 5 ms, combined by overlap-add; needs
#'   no closure instants.
#' @param order_vt Integer. Vocal tract LPC order. \code{NULL} (default) uses
#'   COVAREP's \code{2 * round(fs/2000) + 4}.
#' @param order_gl Integer. Glottal source LPC order. \code{NULL} (default) uses
#'   COVAREP's \code{2 * round(fs/4000)}.
#' @param leaky_coef Numeric. Coefficient of the leaky integrator (lip radiation),
#'   strictly between 0 and 1. Default 0.99.
#' @param hpfilt Logical or integer. Number of times the high-pass filter is
#'   applied; \code{TRUE} = 1, \code{FALSE} = 0. Default \code{TRUE}.
#' @param toFile Logical. If \code{TRUE}, write SSFF output files and return the count written. If \code{FALSE}, return an \code{AsspDataObj} (a list for several files). Default \code{FALSE}.
#' @param explicitExt Character. Output file extension. Default \code{"glf"}.
#' @param outputDirectory The directory where the output file should be stored. If not defined (NULL), the output is placed in the same folder as the media file.
#' @param verbose Logical. Show progress messages.
#' @param ... Currently unused.
#'
#' @return If \code{toFile = FALSE}: an \code{AsspDataObj} with tracks
#'   \describe{
#'     \item{\code{glottal_flow}}{REAL64, glottal flow, n_samples x 1.}
#'     \item{\code{glottal_derivative}}{REAL64, derivative of the glottal flow, n_samples x 1.}
#'   }
#'   The sample rate of the object is the audio sample rate and
#'   \code{start_time = beginTime}. For several files a list with one slot per
#'   file; a file that fails gives a warning and a \code{NULL} slot.
#'   If \code{toFile = TRUE}: the number of files written, invisibly.
#'
#' @details
#' Orders, leaky coefficient and high-pass count default to the values the COVAREP
#' scripts pass to \code{iaif_gci} (\code{p_vt = 2*round(fs/2000)+4},
#' \code{p_gl = 2*round(fs/4000)}, \code{d = 0.99}, \code{hpfilt = 1}).
#'
#' Polarity: as in the COVAREP scripts, the signal is multiplied by its polarity
#' (decided by RESKEW, \code{covarepr::cvp_polarity_reskew()}) before analysis, for
#' both methods; with no decision the polarity is taken as 1 with a warning.
#' The \code{"gci"} method uses the same pipeline as
#' \code{\link{lst_covarep_gci_sedreams}} (voiced GCIs only). A signal with fewer
#' than two usable GCIs (silence, noise) is skipped with a warning.
#'
#' @references \insertCite{Alku1992}{superassp}
#'
#' @seealso
#' \code{\link{lst_covarep_vq}} for voice quality parameters,
#' \code{\link{trk_gfmiaif}} for GFM-IAIF (LP-coefficient output)
#'
#' @examples
#' \dontrun{
#' glottal <- trk_covarep_iaif("vowel.wav")
#' plot(glottal$glottal_flow, type = "l", ylab = "Glottal flow")
#'
#' # Fixed frames, no closure instants
#' trk_covarep_iaif("vowel.wav", method = "ola")
#' }
#'
#' @usage trk_covarep_iaif(
#'   listOfFiles,
#'   beginTime = 0,
#'   endTime = 0,
#'   method = c("gci", "ola"),
#'   order_vt = NULL,
#'   order_gl = NULL,
#'   leaky_coef = 0.99,
#'   hpfilt = TRUE,
#'   toFile = FALSE,
#'   explicitExt = "glf",
#'   outputDirectory = NULL,
#'   verbose = TRUE,
#'   ...
#' )
#' @export
trk_covarep_iaif <- function(listOfFiles,
                             beginTime = 0.0,
                             endTime = 0.0,
                             method = c("gci", "ola"),
                             order_vt = NULL,
                             order_gl = NULL,
                             leaky_coef = 0.99,
                             hpfilt = TRUE,
                             toFile = FALSE,
                             explicitExt = "glf",
                             outputDirectory = NULL,
                             verbose = TRUE,
                             ...) {

  .require_covarepr("trk_covarep_iaif")
  method <- rlang::arg_match(method)

  if (is.null(listOfFiles) || length(listOfFiles) == 0) {
    cli::cli_abort("No input files specified in {.arg listOfFiles}")
  }
  # Validate every argument before the per-file loop.
  if (!is.numeric(leaky_coef) || length(leaky_coef) != 1L || !is.finite(leaky_coef) ||
      leaky_coef <= 0 || leaky_coef >= 1) {
    cli::cli_abort("{.arg leaky_coef} must be a single number strictly between 0 and 1 (typically 0.95-0.99).")
  }
  check_order <- function(v, nm) {
    if (!is.null(v) && !(is.numeric(v) && length(v) == 1L && is.finite(v) && v >= 1 && v == round(v))) {
      cli::cli_abort("{.arg {nm}} must be NULL or a single positive whole number.")
    }
  }
  check_order(order_vt, "order_vt")
  check_order(order_gl, "order_gl")
  if (is.logical(hpfilt) && length(hpfilt) == 1L && !is.na(hpfilt)) {
    hpfilt <- as.integer(hpfilt)
  } else if (!(is.numeric(hpfilt) && length(hpfilt) == 1L && is.finite(hpfilt) &&
               hpfilt >= 0 && hpfilt == round(hpfilt))) {
    cli::cli_abort("{.arg hpfilt} must be TRUE, FALSE or a single non-negative whole number.")
  } else {
    hpfilt <- as.integer(hpfilt)
  }

  listOfFiles <- fast_strip_file_protocol(listOfFiles)
  listOfFiles <- normalizePath(path.expand(listOfFiles), mustWork = FALSE)
  files_exist <- file.exists(listOfFiles)
  if (!all(files_exist)) {
    cli::cli_abort(c(
      "!" = "Some files do not exist:",
      "x" = "{.file {fast_basename(listOfFiles[!files_exist])}}"
    ))
  }

  n_files <- length(listOfFiles)
  beginTime <- fast_recycle_times(if (is.null(beginTime)) 0.0 else beginTime, n_files)
  endTime <- fast_recycle_times(if (is.null(endTime)) 0.0 else endTime, n_files)

  makeOutputDirectory(outputDirectory, FALSE, "trk_covarep_iaif")

  results <- vector("list", n_files)

  if (verbose && n_files > 1) {
    cli::cli_progress_bar("Glottal inverse filtering", total = n_files)
  }

  for (i in seq_len(n_files)) {
    file_path <- listOfFiles[i]

    # One bad file (unreadable, silent, too few GCIs) must not stop the batch.
    results[i] <- list(tryCatch({
      w <- .cvp_load_wave(file_path, beginTime[i], endTime[i], fn = "trk_covarep_iaif")
      if (method == "gci") {
        p <- .cvp_gci_pipeline(w$x, w$fs, fn = "trk_covarep_iaif", file = file_path)
        if (length(p$gci) < 2L) {
          cli::cli_abort("fewer than 2 glottal closure instants detected.")
        }
        x <- p$polarity * w$x
        r <- .cvp_call(
          covarepr::cvp_iaif_gci(x, w$fs, p$gci / w$fs, p_vt = order_vt, p_gl = order_gl,
                                 d = leaky_coef, hpfilt = hpfilt),
          fn = "trk_covarep_iaif", file = file_path, fs = w$fs
        )
      } else {
        pol <- .cvp_call(covarepr::cvp_polarity_reskew(w$x, w$fs),
                         fn = "trk_covarep_iaif", file = file_path, fs = w$fs)
        if (!isTRUE(pol %in% c(-1, 1))) {
          cli::cli_warn("{.fn trk_covarep_iaif}: no polarity decision for {.file {basename(file_path)}}; assuming 1.")
          pol <- 1
        }
        r <- .cvp_call(
          covarepr::cvp_iaif_ola(pol * w$x, w$fs, p_vt = order_vt, p_gl = order_gl,
                                 d = leaky_coef, hpfilt = hpfilt),
          fn = "trk_covarep_iaif", file = file_path, fs = w$fs
        )
      }
      n <- length(r$g)
      if (n == 0L || length(r$gd) != n) {
        cli::cli_abort("IAIF returned no output.")
      }
      out_obj <- list(
        glottal_flow = matrix(as.numeric(r$g), ncol = 1),
        glottal_derivative = matrix(as.numeric(r$gd), ncol = 1)
      )
      attr(out_obj, "trackFormats") <- rep("REAL64", 2L)
      attr(out_obj, "sampleRate")   <- as.numeric(w$fs)
      attr(out_obj, "origFreq")     <- as.numeric(w$fs)
      attr(out_obj, "startTime")    <- as.numeric(beginTime[i])
      attr(out_obj, "startRecord")  <- 1L
      attr(out_obj, "endRecord")    <- as.integer(n)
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
      cli::cli_warn(c("{.fn trk_covarep_iaif}: {.file {basename(file_path)}} skipped.",
                      "x" = "{conditionMessage(e)}"))
      if (toFile) FALSE else NULL
    }))

    if (verbose && n_files > 1) cli::cli_progress_update()
  }

  if (verbose && n_files > 1) cli::cli_progress_done()

  if (toFile) {
    n_success <- sum(unlist(results), na.rm = TRUE)
    if (verbose) cli::cli_inform("Successfully processed {n_success} of {n_files} file{?s}")
    return(invisible(n_success))
  }
  # Failed files stay as NULL entries so positions match listOfFiles.
  if (n_files == 1) results[[1]] else results
}

attr(trk_covarep_iaif, "ext") <- "glf"
attr(trk_covarep_iaif, "tracks") <- c("glottal_flow", "glottal_derivative")
attr(trk_covarep_iaif, "outputType") <- "SSFF"
attr(trk_covarep_iaif, "nativeFiletypes") <- c("wav", "flac", "mp3", "mp4", "mkv", "avi")
