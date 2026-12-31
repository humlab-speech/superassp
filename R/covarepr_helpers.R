# Internal plumbing for the covarepr-backed wrappers.
# covarepr (GitHub: humlab-speech/covarepr) holds the COVAREP algorithms; superassp holds thin
# wrappers (audio loading, windowing, polarity/GCI plumbing, SSFF/JSTF output). It is a
# Suggests-only dependency: every wrapper calls `.require_covarepr()` first (via `.cvp_call()` or
# directly) and aborts with an install hint when it is absent. Wrapper tests are gated on
# `skip_if_not_installed("covarepr")`; the tight MATLAB parity bounds additionally on
# `.cvp_exact_platform()` (tests/testthat/helper-covarepr-exact.R, env var `CVP_EXACT`).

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
  v <- .covarepr_version()
  if (!is.null(v) && v < .covarepr_min_version) {
    cli::cli_abort(c(
      "{.fn {fn}} needs {.pkg covarepr} >= {.val {as.character(.covarepr_min_version)}}, found {.val {as.character(v)}}.",
      "i" = "Update it with {.code remotes::install_github(\"humlab-speech/covarepr\")}."
    ))
  }
  invisible(TRUE)
}

# Keep in step with `covarepr (>= ...)` in DESCRIPTION Suggests.
.covarepr_min_version <- package_version("0.3.0")

# Installed covarepr version, or NULL when it cannot be determined.
.covarepr_version <- function() {
  tryCatch(utils::packageVersion("covarepr"), error = function(e) NULL)
}

#' How to decode a file at full resolution.
#'
#' `read_audio()` (ASSP reader) is exact only for integer PCM at 16 or 32 bits;
#' it narrows 24-bit PCM to 16 bits, and float / compressed containers differ. Those go through `av::read_audio_bin()`,
#' which always yields left-justified int32 (scale 2^31).
#' @return `list(route = "assp" | "av", bits = integer)`
#' @keywords internal
#' @noRd
.cvp_route <- function(file) {
  a <- tryCatch(av::av_media_info(file)$audio, error = function(e) NULL)
  codec <- if (is.null(a)) "" else as.character(a$codec)
  m <- regmatches(codec, regexec("^pcm_s(\\d+)le$", codec))[[1]]
  # wav only: the exactness of the ASSP reader was verified for WAV PCM; other
  # containers (au, aiff, ...) take the av path.
  native <- tolower(tools::file_ext(file)) == "wav"
  if (native && length(m) == 2L && m[2] %in% c("16", "32")) {
    return(list(route = "assp", bits = as.integer(m[2])))
  }
  list(route = "av", bits = 32L)
}

#' Load audio for covarepr at full resolution.
#'
#' Channel 1, scaled to \[-1, 1\] with the source bit depth preserved (no int16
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
    # Window past EOF is detected here so genuine read errors (missing or
    # corrupt file, bad argument) from read_audio() propagate unchanged.
    dur <- av::av_media_info(file)$duration
    if (begin > 0 && begin >= dur) {
      cli::cli_abort("{.fn {fn}}: window ({begin}, {end}) selects no samples of {.file {basename(file)}}.")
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

#' Call a covarepr function with superassp's reporting conventions.
#'
#' Single place where a `covarepr::cvp_*` call is made. Checks that covarepr is
#' installed, turns covarepr's untabulated-sample-rate warning ("parity with
#' MATLAB COVAREP is not established") into one `cli` warning per file and rate
#' per session, re-signals any other covarepr warning through `cli`, and turns a
#' covarepr error into a `cli` error that names the function and file (the
#' original condition is kept as `parent`).
#' @param expr Expression calling a `covarepr::cvp_*` function (lazy).
#' @param fn Name of the calling user-facing function.
#' @param file Input path, used in messages.
#' @param fs Sample rate in Hz, used to key the once-per-rate warning.
#' @return The value of `expr`.
#' @keywords internal
#' @noRd
.cvp_call <- function(expr, fn, file = "", fs = NA_real_) {
  .require_covarepr(fn)
  withCallingHandlers(
    tryCatch(expr, error = function(e) {
      cli::cli_abort(
        "{.fn {fn}} failed on {.file {basename(file)}}: {conditionMessage(e)}",
        parent = e, call = NULL
      )
    }),
    warning = function(w) {
      msg <- conditionMessage(w)
      if (grepl("parity with MATLAB COVAREP is not established", msg, fixed = TRUE)) {
        cli::cli_warn(
          c("{.fn {fn}}: no tabulated filter design for {fs} Hz.",
            "i" = "Parity with MATLAB COVAREP is not established at this sample rate."),
          .frequency = "once",
          .frequency_id = paste0("superassp_cvp_untabulated_", fn, "_",
                                 normalizePath(file, mustWork = FALSE), "_", fs)
        )
      } else {
        cli::cli_warn("{.fn {fn}}: {msg}")
      }
      invokeRestart("muffleWarning")
    }
  )
}

#' The COVAREP-script GCI pipeline on covarepr.
#'
#' Shared by `lst_covarep_gci_sedreams()` and the IAIF / voice-quality wrappers.
#' Order of operations (as in COVAREP's analysis script): polarity (RESKEW when
#' `polarity` is NULL; no decision -> 1 with a warning), `x <- polarity * x`,
#' SRH (50-500 Hz, 10 ms) for `f0mean` (median F0 of voiced frames with
#' 50 < F0 < 500, when `f0mean` is NULL) and the VUV decision,
#' `cvp_gci_sedreams(x, fs, f0mean, 1)`, `round(gci * fs)`, drop GCIs < 1,
#' non-finite or beyond the signal, (`voiced_only`) drop GCIs where the VUV
#' interpolated to the sample grid is < 0.5, `unique`, sorted. A warning is given
#' when covarepr returned the GCIs out of time order.
#' @param x Numeric signal in \[-1, 1\].
#' @param fs Sample rate (Hz).
#' @param f0mean,polarity,voiced_only See `lst_covarep_gci_sedreams()`.
#' @param fn Name of the calling user-facing function.
#' @param file Input path, used in messages.
#' @return `list(gci, f0mean, polarity)`: `gci` integer vector of **1-based
#'   sample indices** into `x` (divide by `fs` for seconds), ascending and
#'   unique; `f0mean` in Hz (`NA_real_` when no voiced frame exists, then `gci`
#'   is empty and a warning is given); `polarity` the value applied (1 or -1).
#' @keywords internal
#' @noRd
.cvp_gci_pipeline <- function(x, fs, f0mean = NULL, polarity = NULL,
                              voiced_only = TRUE, fn, file = "") {
  if (is.null(polarity)) {
    polarity <- .cvp_call(covarepr::cvp_polarity_reskew(x, fs), fn = fn, file = file, fs = fs)
    if (!isTRUE(polarity %in% c(-1, 1))) {
      cli::cli_warn("{.fn {fn}}: no polarity decision for {.file {basename(file)}}; assuming 1.")
      polarity <- 1
    }
  }
  if (!isTRUE(polarity %in% c(-1, 1))) {
    cli::cli_abort("{.arg polarity} must be 1 or -1.")
  }
  x <- polarity * x
  none <- list(gci = integer(0), f0mean = NA_real_, polarity = polarity)

  srh <- NULL
  if (is.null(f0mean) || voiced_only) {
    srh <- .cvp_call(covarepr::cvp_pitch_srh(x, fs, 50, 500, 10), fn = fn, file = file, fs = fs)
  }
  if (is.null(f0mean)) {
    v <- srh$F0s > 50 & srh$F0s < 500 & srh$VUVDecisions == 1
    f0mean <- if (any(v)) stats::median(srh$F0s[v]) else NA_real_
  }
  if (is.na(f0mean)) {
    cli::cli_warn("{.fn {fn}}: no voiced frames in {.file {basename(file)}}; no GCIs detected.")
    return(none)
  }

  graw <- .cvp_call(covarepr::cvp_gci_sedreams(x, fs, f0mean, 1), fn = fn, file = file, fs = fs)
  g <- round(as.numeric(graw$gci) * fs)
  g <- g[is.finite(g) & g >= 1 & g <= length(x)]
  if (is.unsorted(g)) {
    cli::cli_warn(c(
      "{.fn {fn}}: covarepr returned GCIs out of time order for {.file {basename(file)}}; sorted.",
      "i" = "Out-of-order GCIs indicate an unreliable F0 estimate; consider setting {.arg f0mean}."
    ))
  }
  if (voiced_only) {
    vuv <- stats::approx(round(srh$time * fs), srh$VUVDecisions, xout = g, rule = 1)$y
    vuv[is.na(vuv)] <- 0
    g <- g[vuv >= 0.5]
  }
  list(gci = as.integer(sort(unique(g))), f0mean = f0mean, polarity = polarity)
}

#' Validate user-supplied glottal closure instants (seconds).
#'
#' @param x Numeric vector of times in seconds (first sample at 1/fs).
#' @param arg Argument name for messages.
#' @return Sorted unique numeric vector (at least two values).
#' @keywords internal
#' @noRd
.cvp_check_gci_times <- function(x, arg = "gci_times") {
  if (!is.numeric(x)) cli::cli_abort("{.arg {arg}} must be a numeric vector of times in seconds.")
  if (anyNA(x) || any(!is.finite(x)) || any(x <= 0)) {
    cli::cli_abort("{.arg {arg}} must be finite and positive (seconds; the first sample is at 1/fs).")
  }
  x <- sort(unique(as.numeric(x)))
  if (length(x) < 2L) cli::cli_abort("{.arg {arg}} needs at least 2 distinct closure instants.")
  x
}

#' COVAREP voice-quality pipeline on covarepr: IAIF (GCI variant) + get_vq_params.
#'
#' As in COVAREP's analysis script: polarity, GCIs (detected with
#' `.cvp_gci_pipeline()`, or supplied), `cvp_iaif_gci(polarity * x, fs, GCI/fs)`,
#' `cvp_get_vq_params(g, gd, fs, GCI/fs)`. covarepr's returned times are one
#' sample after each instant (COVAREP convention), so instants are `gci / fs`
#' and the returned time is `(gci + 1) / fs`.
#' @param w List `(x, fs)` from `.cvp_load_wave()`.
#' @param gci_times Optional closure instants in seconds (`gci / fs`), already
#'   validated; instants beyond the signal are dropped.
#' @param f0mean Optional mean F0 (Hz) for SEDREAMS; NULL = from SRH.
#' @param fn,file Calling function and input path, for messages.
#' @return `list(vq, g, gd, gci, fs, polarity)`; `gci` 1-based sample indices.
#' @keywords internal
#' @noRd
.cvp_vq_analyse <- function(w, gci_times = NULL, f0mean = NULL, fn, file = "") {
  fs <- w$fs
  if (!isTRUE(abs(fs - round(fs)) < 1e-9)) {
    cli::cli_abort(c(
      "sample rate {fs} Hz is not a whole number; covarepr's voice quality needs a whole rate.",
      "i" = "Resample the audio to a whole rate first (e.g. with {.fn prep_recode})."
    ))
  }
  if (is.null(gci_times)) {
    p <- .cvp_gci_pipeline(w$x, fs, f0mean = f0mean, fn = fn, file = file)
    gci <- p$gci
    pol <- p$polarity
  } else {
    pol <- .cvp_call(covarepr::cvp_polarity_reskew(w$x, fs), fn = fn, file = file, fs = fs)
    if (!isTRUE(pol %in% c(-1, 1))) {
      cli::cli_warn("{.fn {fn}}: no polarity decision for {.file {basename(file)}}; assuming 1.")
      pol <- 1
    }
    gci <- round(gci_times * fs)
    gci <- as.integer(sort(unique(gci[gci >= 1 & gci <= length(w$x)])))
  }
  if (length(gci) < 2L) {
    cli::cli_abort("fewer than 2 glottal closure instants available.")
  }
  r <- .cvp_call(
    covarepr::cvp_iaif_gci(pol * w$x, fs, gci / fs),
    fn = fn, file = file, fs = fs
  )
  if (length(r$g) == 0L || length(r$gd) != length(r$g)) cli::cli_abort("IAIF returned no output.")
  vq <- .cvp_call(covarepr::cvp_get_vq_params(r$g, r$gd, fs, gci / fs),
                  fn = fn, file = file, fs = fs)
  list(vq = vq, g = r$g, gd = r$gd, gci = gci, fs = fs, polarity = pol)
}

#' Batch driver shared by all the `trk_*` covarepr wrappers (srh, iaif, vq_gci, env_te, mdq, gci_se_vq, peakslope, creak, hmpd, vad_drugman, cgdzp).
#'
#' Validates the inputs once, then loops over files: load channel 1 at full
#' resolution, call `analyse(w, file, begin)` (returns an `AsspDataObj`), write SSFF when
#' `toFile`. A failing file gives a warning and a `NULL` slot (`FALSE` when
#' writing); the batch continues.
#' @param analyse Function `(w, file, begin)` -> `AsspDataObj`; `w` is `list(x, fs, index)` (`.cvp_load_wave()` result plus `index`, the file's position in `listOfFiles`), `file` the normalised input path, `begin` the window start (s) for that file.
#' @return `toFile = FALSE`: one object or a list (slots keep file positions);
#'   `toFile = TRUE`: the number of files written, invisibly.
#' @keywords internal
#' @noRd
.cvp_trk_batch <- function(fn, listOfFiles, beginTime, endTime, toFile, explicitExt,
                           outputDirectory, verbose, analyse) {
  if (is.null(listOfFiles) || length(listOfFiles) == 0) {
    cli::cli_abort("No input files specified in {.arg listOfFiles}")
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
  beginTime <- if (is.null(beginTime)) 0.0 else beginTime
  endTime <- if (is.null(endTime)) 0.0 else endTime
  if (length(beginTime) == 1) beginTime <- rep(beginTime, n_files)
  if (length(endTime) == 1) endTime <- rep(endTime, n_files)

  makeOutputDirectory(outputDirectory, FALSE, fn)
  if (verbose) format_apply_msg(fn, n_files, beginTime, endTime)

  results <- vector("list", n_files)
  if (verbose && n_files > 1) {
    cli::cli_progress_bar(
      "Processing files", total = n_files,
      format = "{cli::pb_spin} {cli::pb_current}/{cli::pb_total} | ETA: {cli::pb_eta}"
    )
  }
  for (i in seq_len(n_files)) {
    file_path <- listOfFiles[i]
    results[i] <- list(tryCatch({
      w <- .cvp_load_wave(file_path, beginTime[i], endTime[i], fn = fn)
      w$index <- i
      out_obj <- analyse(w, file_path, beginTime[i])
      if (toFile) {
        write_ssff(out_obj, generate_output_path(file_path, explicitExt, outputDirectory))
        TRUE
      } else {
        out_obj
      }
    }, error = function(e) {
      cli::cli_warn(c("{.fn {fn}}: {.file {basename(file_path)}} skipped.",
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
  if (n_files == 1) results[[1]] else results
}

#' Creak detection in pieces below covarepr's exact-`filtfilt` limit.
#'
#' MATLAB's `filtfilt` changes algorithm at 10000 samples; covarepr reproduces
#' it bit for bit only below that. `x` is cut into non-overlapping pieces of at
#' most `max_len` (9999) samples, each a whole number of 10 ms hops (so the
#' per-piece 10 ms frame grids join into one continuous grid); pieces differ by
#' at most one hop and the last one also holds the sub-hop remainder. Each piece
#' goes through `cvp_detect_creaky_voice()`; sample numbers are offset by the
#' piece start and the pieces concatenated in order.
#' @param x,fs Signal and rate.
#' @param call Function `(x_piece, fs)` -> covarepr result (so the caller can
#'   route it through `.cvp_call()`).
#' @param max_len Largest piece length in samples.
#' @return `list(creak_pp, creak_bin)`, each an n x 2 matrix (value, 1-based sample number into `x`);
#'   attribute `silent_start`: start times (s) of digitally silent pieces (output 0 there).
#' @keywords internal
#' @noRd
.cvp_creak_segmented <- function(x, fs, call, max_len = 9999L) {
  n <- length(x)
  hop <- fs / 100                                  # samples per 10 ms
  k_max <- max(1L, floor((max_len - ceiling(hop)) / hop))   # hops per piece, leaving room for the remainder
  n_hops <- floor(n / hop)
  n_pieces <- max(1L, ceiling(n_hops / k_max))
  # equal pieces in hops; the first (n_hops %% n_pieces) get one extra hop
  k <- rep(n_hops %/% n_pieces, n_pieces) + (seq_len(n_pieces) <= n_hops %% n_pieces)
  ends <- cumsum(k)
  starts <- c(0L, utils::head(ends, -1L))
  e <- pmin(n, round(ends * hop)); e[n_pieces] <- n
  s0 <- round(starts * hop)                         # 0-based offset of each piece
  silent <- logical(n_pieces)
  parts <- lapply(seq_len(n_pieces), function(j) {
    xp <- x[(s0[j] + 1L):e[j]]
    if (!any(xp != 0)) {
      # digitally silent piece: covarepr errors (power contour all zero); give 0 on the same
      # 10 ms grid a non-silent piece of this length would have (floor(length / hop) frames)
      silent[j] <<- TRUE
      m <- floor(length(xp) / hop)
      smp <- round(seq_len(m) * 0.01 * fs) + s0[j]
      return(list(creak_pp = cbind(rep(0, m), smp), creak_bin = cbind(rep(0, m), smp)))
    }
    r <- call(xp, fs)
    r$creak_pp[, 2L] <- r$creak_pp[, 2L] + s0[j]
    r$creak_bin[, 2L] <- r$creak_bin[, 2L] + s0[j]
    r
  })
  if (all(silent)) cli::cli_abort("the signal is digitally silent (power contour is all zero).")
  out <- list(creak_pp = do.call(rbind, lapply(parts, `[[`, "creak_pp")),
              creak_bin = do.call(rbind, lapply(parts, `[[`, "creak_bin")))
  attr(out, "silent_start") <- s0[silent] / fs   # seconds, relative to x
  out
}

#' Evaluate `expr` with a fixed RNG seed, then restore the caller's RNG state.
#'
#' `seed = NULL` leaves the generator alone (`expr` runs unseeded). Otherwise
#' `set.seed(seed)` is called and, on exit, `.Random.seed` is put back (or removed
#' when the session had none), so seeding a covarepr call does not disturb the user's
#' random stream.
#' @param seed `NULL` or a single finite number.
#' @param expr Expression (lazy).
#' @keywords internal
#' @noRd
.cvp_with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  genv <- globalenv()
  had <- exists(".Random.seed", envir = genv, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = genv, inherits = FALSE)
  on.exit({
    if (had) assign(".Random.seed", old, envir = genv)
    else if (exists(".Random.seed", envir = genv, inherits = FALSE)) rm(".Random.seed", envir = genv)
  }, add = TRUE)
  set.seed(seed)
  expr
}
