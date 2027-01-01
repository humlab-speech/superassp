##' SPTK Helper Functions
##'
##' @description Internal helper functions shared across SPTK-based DSP functions
##' @name sptk_helpers
##' @keywords internal
NULL


##' Emit a consistent "Applying fun()" progress message
##'
##' Prints either:
##'   "Applying `fun()` to N recording(s)"
##' or, when a time window is active:
##'   "Applying `fun()` to a X.X second long portion of N recording(s)"
##'
##' @param fun_name Character. Public function name, e.g. "trk_pitch_rapt".
##' @param n_files  Integer. Number of files being processed.
##' @param beginTime Numeric vector of begin times (seconds).
##' @param endTime   Numeric vector of end times (seconds; 0 = end of file).
##' @keywords internal
format_apply_msg <- function(fun_name, n_files, beginTime = NULL, endTime = NULL) {
  has_window <- !is.null(endTime) && any(endTime > 0, na.rm = TRUE)
  if (has_window) {
    durs <- ifelse(endTime > 0, endTime - beginTime, NA_real_)
    durs <- durs[!is.na(durs)]
    if (length(durs) > 0) {
      d <- round(mean(durs), 1)
      cli::cli_inform(
        "Applying {.fun {fun_name}} to a {d} second long portion of {cli::no(n_files)} recording{?s}"
      )
      return(invisible(NULL))
    }
  }
  cli::cli_inform("Applying {.fun {fun_name}} to {cli::no(n_files)} recording{?s}")
}


##' Convert pitch tracking result to AsspDataObj
##'
##' @param pitch_result List with \code{f0}, \code{sample_rate}, and
##'   \code{n_frames} fields.
##' @param windowShift Frame shift in milliseconds
##' @return AsspDataObj with f0 track
##' @keywords internal
create_f0_asspobj <- function(pitch_result, windowShift) {
  # Extract F0 matrix and metadata
  f0_matrix <- pitch_result$f0
  sample_rate <- as.numeric(pitch_result$sample_rate)  # Original sample rate
  n_frames <- as.integer(pitch_result$n_frames)  # Ensure integer
  
  # Calculate effective frame rate
  frame_rate <- 1000.0 / windowShift  # windowShift is in ms

  new_asspdataobj(
    tracks = list(f0 = f0_matrix),
    sampleRate = frame_rate,
    trackFormats = "REAL32",
    endRecord = n_frames,
    origFreq = sample_rate,
    fileInfo = c(20L, 2L)
  )
}


##' Generate output file path for SSFF files
##'
##' @param input_file Input file path
##' @param ext Output extension
##' @param output_dir Output directory (optional)
##' @return Output file path
##' @keywords internal
generate_output_path <- function(input_file, ext, output_dir = NULL) {
  if (is.null(output_dir)) {
    out_dir <- dirname(input_file)
  } else {
    out_dir <- output_dir
  }

  base_name <- fast_file_path_sans_ext(c(basename(input_file)))[1]
  output_file <- file.path(out_dir, paste0(base_name, ".", ext))

  return(output_file)
}


##' Convert Snack pitch result (4 tracks) to AsspDataObj
##'
##' @param res List from snackp_cpp (f0, voicing, rms, acpeak, sample_rate, n_frames)
##' @param windowShift Frame shift in milliseconds
##' @return AsspDataObj with f0, voicing, rms, acpeak tracks
##' @keywords internal
create_snackp_asspobj <- function(res, windowShift) {
  n_frames   <- as.integer(res$n_frames)
  frame_rate <- 1000.0 / windowShift

  new_asspdataobj(
    tracks = list(f0 = res$f0, voicing = res$voicing,
                  rms = res$rms, acpeak = res$acpeak),
    sampleRate = frame_rate,
    trackFormats = c("REAL32", "REAL32", "REAL32", "REAL32"),
    endRecord = n_frames,
    origFreq = as.numeric(res$sample_rate),
    fileInfo = c(20L, 2L)
  )
}


##' Convert Snack formant result to AsspDataObj
##'
##' @param res List from snackf_cpp (fm, bw, sample_rate, n_frames)
##' @param windowShift Frame shift in milliseconds
##' @param numFormants Number of formants
##' @return AsspDataObj with fm and bw tracks
##' @keywords internal
create_formant_asspobj <- function(res, windowShift, numFormants) {
  n_frames   <- as.integer(res$n_frames)
  frame_rate <- 1000.0 / windowShift

  new_asspdataobj(
    tracks = list(fm = res$fm, bw = res$bw),
    sampleRate = frame_rate,
    trackFormats = c("REAL32", "REAL32"),
    endRecord = n_frames,
    origFreq = as.numeric(res$sample_rate),
    fileInfo = c(20L, 2L)
  )
}


##' Convert CheapTrick result to AsspDataObj
##'
##' @param ct_result List with \code{spectrogram}, \code{sample_rate},
##'   \code{n_frames}, and \code{fft_size} fields.
##' @param windowShift Frame shift in milliseconds
##' @return AsspDataObj with 'sp' track (n_frames x fft_size/2+1 matrix)
##' @keywords internal
create_spectrogram_asspobj <- function(ct_result, windowShift) {
  n_frames   <- as.integer(ct_result$n_frames)
  frame_rate <- 1000.0 / windowShift

  out_obj <- new_asspdataobj(
    tracks = list(sp = ct_result$spectrogram),
    sampleRate = frame_rate,
    trackFormats = "REAL32",
    endRecord = n_frames,
    origFreq = as.numeric(ct_result$sample_rate),
    fileInfo = c(20L, 2L)
  )
  attr(out_obj, "fft_size") <- as.integer(ct_result$fft_size)
  out_obj
}


##' Convert D4C aperiodicity result to AsspDataObj
##'
##' @param ap_result List with \code{aperiodicity}, \code{sample_rate}, and
##'   \code{n_frames} fields.
##' @param windowShift Frame shift in milliseconds
##' @return AsspDataObj with aperiodicity track
##' @keywords internal
create_aperiodicity_asspobj <- function(ap_result, windowShift) {
  # Extract aperiodicity matrix and metadata
  ap_matrix <- ap_result$aperiodicity
  sample_rate <- as.numeric(ap_result$sample_rate)  # Original sample rate
  n_frames <- as.integer(ap_result$n_frames)  # Ensure integer
  
  # Calculate effective frame rate
  frame_rate <- 1000.0 / windowShift  # windowShift is in ms

  new_asspdataobj(
    tracks = list(aperiodicity = ap_matrix),
    sampleRate = frame_rate,
    trackFormats = "REAL32",
    endRecord = n_frames,
    origFreq = sample_rate,
    fileInfo = c(20L, 2L)
  )
}
