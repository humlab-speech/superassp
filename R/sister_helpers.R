# Internal plumbing for the Voxit/WORLD/SAcC wrappers.
#
# voxitr, rsacc and worldr (GitHub: humlab-speech/*) hold the algorithms. superassp
# keeps the file/batch loader, SSFF/JSTF output and argument conventions. They are
# Suggests-only dependencies, like covarepr: each wrapper aborts with an install
# hint when its package is missing.

#' Is the sister package installed?
#' @keywords internal
#' @noRd
voxitr_available <- function() requireNamespace("voxitr", quietly = TRUE)

#' @keywords internal
#' @noRd
rsacc_available <- function() requireNamespace("rsacc", quietly = TRUE)

#' @keywords internal
#' @noRd
worldr_available <- function() requireNamespace("worldr", quietly = TRUE)

# Keep these in step with the versions in DESCRIPTION Suggests.
.sister_min_versions <- list(
  voxitr = package_version("0.1.0"),
  rsacc  = package_version("0.1.0"),
  worldr = package_version("0.1.0")
)

.sister_repos <- c(
  voxitr = "humlab-speech/voxitr",
  rsacc  = "humlab-speech/rsacc",
  worldr = "humlab-speech/worldr"
)

.sister_version <- function(pkg) {
  tryCatch(utils::packageVersion(pkg), error = function(e) NULL)
}

.sister_check_version <- function(pkg, fn) {
  v <- .sister_version(pkg)
  min <- .sister_min_versions[[pkg]]
  if (!is.null(v) && v < min) {
    cli::cli_abort(c(
      "{.fn {fn}} needs {.pkg {pkg}} >= {as.character(min)}, found {as.character(v)}.",
      "i" = "Update it with {.code remotes::install_github(\"{(.sister_repos[[pkg]])}\")}."
    ))
  }
  invisible(TRUE)
}

.sister_abort <- function(pkg, fn) {
  cli::cli_abort(c(
    "{.fn {fn}} needs the {.pkg {pkg}} package.",
    "i" = "Install it with {.code remotes::install_github(\"{(.sister_repos[[pkg]])}\")}."
  ))
}

#' Abort with an install hint when voxitr is missing or too old.
#' @keywords internal
#' @noRd
.require_voxitr <- function(fn) {
  if (!voxitr_available()) .sister_abort("voxitr", fn)
  .sister_check_version("voxitr", fn)
}

#' @keywords internal
#' @noRd
.require_rsacc <- function(fn) {
  if (!rsacc_available()) .sister_abort("rsacc", fn)
  .sister_check_version("rsacc", fn)
}

#' @keywords internal
#' @noRd
.require_worldr <- function(fn) {
  if (!worldr_available()) .sister_abort("worldr", fn)
  .sister_check_version("worldr", fn)
}

#' Load audio at full resolution for the sister packages
#'
#' Channel 1, scaled to \[-1, 1\] with the source bit depth preserved (no int16
#' quantisation). WAV 16/32-bit integer PCM takes the exact ASSP reader; other
#' containers take `av::read_audio_bin()/2^31`. A window that selects no samples
#' aborts. Same conventions as the covarepr loader.
#' @return `list(x = numeric vector, fs = sample rate)`
#' @keywords internal
#' @noRd
.load_wave_exact <- function(file, begin = 0, end = 0, fn) {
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
    # Window past EOF is detected here so genuine read errors (missing or
    # corrupt file, bad argument) from read_audio() propagate unchanged.
    dur <- av::av_media_info(file)$duration
    if (begin > 0 && begin >= dur) {
      cli::cli_abort("{.fn {fn}}: window ({.arg beginTime} = {begin}, {.arg endTime} = {end}) selects no samples of {.file {basename(file)}}.")
    }
    obj <- read_audio(fname = file, begin = begin, end = end)
    m <- as.matrix(obj[[1L]])
    fs <- sample_rate(obj)
    # One window convention on both routes: samples round(begin*fs)+1 .. round(end*fs).
    # read_audio() returns one sample more at the end; trim it.
    if (end > 0) {
      n_win <- round(end * fs) - round(begin * fs)
      if (nrow(m) > n_win) m <- m[seq_len(n_win), , drop = FALSE]
    }
    div <- 2^(r$bits - 1L)
  }
  if (nrow(m) == 0L) {
    cli::cli_abort("{.fn {fn}}: window ({.arg beginTime} = {begin}, {.arg endTime} = {end}) selects no samples of {.file {basename(file)}}.")
  }
  if (ncol(m) > 1L) {
    cli::cli_warn(
      "{.file {basename(file)}} has {ncol(m)} channels; {.fn {fn}} uses channel 1 only.",
      .frequency = "once",
      .frequency_id = paste0("superassp_channels_", fn, "_",
                             normalizePath(file, mustWork = FALSE))
    )
  }
  list(x = as.numeric(m[, 1L]) / div, fs = fs)
}

# WORLD's CheapTrick FFT size for a lower F0 bound, matching worldr's default
# formula `pow2_at_least(3 * fs / 71 + 1)`.
.worldr_fft_size <- function(fs, f0_floor) {
  if (!is.numeric(f0_floor) || length(f0_floor) != 1L || !is.finite(f0_floor) || f0_floor <= 0) {
    cli::cli_abort("{.arg f0_floor} must be a single positive number.")
  }
  max(8, 2^ceiling(log2(3 * fs / f0_floor + 1)))
}

# Resolve an explicit FFT size or derive it from f0_floor; NULL uses worldr's default.
.resolve_worldr_fft_size <- function(fs, f0_floor = NULL, fft_size = NULL) {
  if (!is.null(fft_size)) {
    if (!is.numeric(fft_size) || length(fft_size) != 1L ||
        !is.finite(fft_size) || fft_size < 8 || fft_size %% 2 != 0) {
      cli::cli_abort("{.arg fft_size} must be a single even number of at least 8.")
    }
    return(as.integer(fft_size))
  }
  if (!is.null(f0_floor)) {
    return(as.integer(.worldr_fft_size(fs, f0_floor)))
  }
  NULL
}

# Convert a worldr F0 result to AsspDataObj, optionally with its voicing track.
.worldr_f0_asspobj <- function(f0, fs, windowShift, voicing = NULL) {
  tracks <- list(f0 = matrix(as.numeric(f0), ncol = 1L))
  track_formats <- "REAL32"
  if (!is.null(voicing)) {
    tracks$voicing <- matrix(as.numeric(voicing), ncol = 1L)
    track_formats <- c(track_formats, "REAL32")
  }
  new_asspdataobj(
    tracks = tracks,
    sampleRate = 1000.0 / windowShift,
    trackFormats = track_formats,
    endRecord = length(f0),
    origFreq = as.numeric(fs),
    fileInfo = c(20L, 2L)
  )
}

# Convert an rsacc::sacc() result to an AsspDataObj (fixed 10 ms frames).
create_sacc_asspobj <- function(res, sample_rate, include_posteriors = FALSE) {
  n_frames <- length(res$f0)
  tracks <- list(f0 = matrix(as.numeric(res$f0), ncol = 1L),
                 p_voiced = matrix(as.numeric(res$p_voiced), ncol = 1L))
  track_formats <- c("REAL32", "REAL32")
  if (include_posteriors) {
    if (is.null(res$log_posteriors)) {
      cli::cli_abort("rsacc::sacc() did not return {.field log_posteriors}.")
    }
    tracks$log_posteriors <- t(as.matrix(res$log_posteriors))
    track_formats <- c(track_formats, "REAL32")
  }
  out <- new_asspdataobj(
    tracks = tracks,
    sampleRate = 100.0,
    trackFormats = track_formats,
    endRecord = n_frames,
    origFreq = as.numeric(sample_rate),
    fileInfo = c(20L, 2L)
  )
  attr(out, "frame_centres_offset") <- 0.0125
  out
}
