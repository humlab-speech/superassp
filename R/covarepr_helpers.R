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

#' How to decode a file at full resolution.
#'
#' `read_audio()` (ASSP reader) is exact only for integer PCM at 16 or 32 bits;
#' it narrows 24-bit PCM to 16 bits, and the native/av readers treat float and
#' compressed containers differently. Those go through `av::read_audio_bin()`,
#' which always yields left-justified int32 (scale 2^31).
#' @return `list(route = "assp" | "av", bits = integer)`
#' @keywords internal
#' @noRd
.cvp_route <- function(file) {
  a <- tryCatch(av::av_media_info(file)$audio, error = function(e) NULL)
  codec <- if (is.null(a)) "" else as.character(a$codec)
  m <- regmatches(codec, regexec("^pcm_s(\\d+)le$", codec))[[1]]
  native <- tolower(tools::file_ext(file)) %in% c("wav", "au", "aiff", "aif")
  if (native && length(m) == 2L && m[2] %in% c("16", "32")) {
    return(list(route = "assp", bits = as.integer(m[2])))
  }
  list(route = "av", bits = 32L)
}

#' Load audio for covarepr at full resolution.
#'
#' Channel 1, scaled to [-1, 1] with the source bit depth preserved (no int16
#' quantisation). See `.cvp_route()` for the decoding path. A window that
#' selects no samples (begin at or beyond EOF, or end <= begin) aborts.
#' @return `list(x = numeric vector, fs = sample rate)`
#' @keywords internal
#' @noRd
.cvp_load_wave <- function(file, begin = 0, end = 0, fn) {
  .warn_if_lossy_input(file)
  if (end > 0 && end <= begin) {
    cli::cli_abort("{.fn {fn}}: empty window ({.arg beginTime} = {begin}, {.arg endTime} = {end}).")
  }
  r <- .cvp_route(file)
  if (r$route == "av") {
    raw <- av::read_audio_bin(file)
    fs <- attr(raw, "sample_rate")
    m <- matrix(as.numeric(raw), ncol = attr(raw, "channels"), byrow = TRUE)
    i0 <- if (begin > 0) round(begin * fs) + 1L else 1L
    i1 <- if (end > 0) min(round(end * fs), nrow(m)) else nrow(m)
    m <- if (i0 > i1) m[0L, , drop = FALSE] else m[i0:i1, , drop = FALSE]
    div <- 2^31
  } else {
    obj <- tryCatch(read_audio(fname = file, begin = begin, end = end),
                    error = function(e) NULL)
    m <- if (is.null(obj)) matrix(numeric(), 0L, 1L) else as.matrix(obj[[1L]])
    fs <- if (is.null(obj)) NA else sample_rate(obj)
    div <- 2^(r$bits - 1L)
  }
  if (nrow(m) == 0L) {
    cli::cli_abort("{.fn {fn}}: window ({begin}, {end}) selects no samples of {.file {basename(file)}}.")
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
