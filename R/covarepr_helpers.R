# Internal plumbing for the covarepr-backed wrappers.
# covarepr is a Suggests-only dependency (GitHub: humlab-speech/covarepr).

#' Is covarepr installed?
#' @keywords internal
#' @noRd
covarepr_available <- function() {
  requireNamespace("covarepr", quietly = TRUE)
}

#' Abort with an install hint when covarepr is missing.
#' @param fn Name of the calling user-facing function.
#' @return `invisible(TRUE)`
#' @keywords internal
#' @noRd
.require_covarepr <- function(fn) {
  if (!covarepr_available()) {
    cli::cli_abort(c(
      "{.fn {fn}} needs the {.pkg covarepr} package.",
      "i" = "Install it with {.code remotes::install_github(\"humlab-speech/covarepr\")}."
    ))
  }
  invisible(TRUE)
}

#' Source bit depth of an audio file (16 when it cannot be determined).
#' @keywords internal
#' @noRd
.cvp_bit_depth <- function(file) {
  a <- tryCatch(av::av_media_info(file)$audio, error = function(e) NULL)
  if (is.null(a)) return(16L)
  m <- regmatches(a$codec, regexec("^pcm_[su](\\d+)", a$codec))[[1]]
  if (length(m) == 2L) return(as.integer(m[2]))
  m <- regmatches(a$sample_fmt, regexec("^s(\\d+)", a$sample_fmt))[[1]]
  if (length(m) == 2L) return(as.integer(m[2]))
  16L
}

#' Load audio for covarepr at full resolution.
#'
#' Channel 1, divided by `2^(bits - 1)` so samples lie in [-1, 1] with the
#' source bit depth preserved (no int16 quantisation). `read_audio()` (ASSP
#' reader) narrows 24-bit PCM to 16 bits, so 24-bit files are decoded with
#' `av::read_audio_bin()` (left-justified int32, exact) and windowed here.
#' @return `list(x = numeric vector, fs = sample rate)`
#' @keywords internal
#' @noRd
.cvp_load_wave <- function(file, begin = 0, end = 0, fn) {
  .warn_if_lossy_input(file)
  bits <- .cvp_bit_depth(file)
  if (bits == 24L) {
    raw <- av::read_audio_bin(file)
    fs <- attr(raw, "sample_rate")
    m <- matrix(as.numeric(raw), ncol = attr(raw, "channels"), byrow = TRUE)
    i0 <- if (begin > 0) round(begin * fs) + 1L else 1L
    i1 <- if (end > 0) min(round(end * fs), nrow(m)) else nrow(m)
    m <- m[i0:i1, , drop = FALSE]
    div <- 2^31
  } else {
    obj <- read_audio(fname = file, begin = begin, end = end)
    m <- as.matrix(obj[[1L]])
    fs <- sample_rate(obj)
    div <- 2^(bits - 1L)
  }
  if (ncol(m) > 1L) {
    cli::cli_warn(
      "{.file {basename(file)}} has {ncol(m)} channels; {.fn {fn}} uses channel 1 only.",
      .frequency = "once",
      .frequency_id = paste0("superassp_cvp_channels_", fn, "_",
                             normalizePath(file, mustWork = FALSE))
    )
  }
  list(x = as.numeric(m[, 1L]) / div, fs = fs)
}
