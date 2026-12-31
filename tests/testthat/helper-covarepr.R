# Parity helpers copied verbatim from the covarepr package (tests/testthat/helper-bounds.R
# and the expect_parity() definition in helper-fixtures.R). Bounds approved by the owner on
# 2026-12-05, 2026-12-07 and 2026-12-14. Do not raise a bound without asking.
library(testthat)

# Parity bounds for outputs that cannot be matched to the last digits (causes: QUIRKS.md).
# max|actual - expected| <= bound * max|expected|, each bound just above the largest error
# measured over the committed and full-length fixtures. Approved by the owner 2026-12-05.
# Do not raise one without asking. Everything not named here keeps expect_parity's default.
parity_bounds <- c(
  res = 1e-8,         # LPC residual (lpcresidual, gci_sedreams, chain)
  lpc_coeff = 3e-8,   # lpcresidual's coefficients
  maxlp_res = 7e-10,
  srh = 2e-9,
  mbs = 2e-5,         # gci_sedreams MeanBasedSignal (macOS worst 9e-6; Linux gcc worst 1.31e-5)
  iaif_g = 4e-9, iaif_dg = 4e-9, iaif_a = 4e-9, iaif_ag = 4e-9,
  gci_g = 2e-9, gci_gd = 2e-9, gci_a = 2e-9, gci_ag = 2e-9,       # iaif_gci, chain (Windows gcc worst 1.11e-9)
  ola_g = 3e-8, ola_gd = 3e-8, ola_a = 3e-8, ola_ag = 3e-8
)
# A constant signal through iaif_gci is ill-conditioned: 1-ulp input noise moves our own output as much
parity_exceptions <- list(
  list(case = "^syn_dc__", bounds = c(gci_g = 3e-4, gci_gd = 1e-3, gci_a = 1e-3, gci_ag = 5e-4)),
  # Approved by owner 2026-12-07: SVD excerpts at 50 kHz, a rate with no tabulated filter
  # design (computed designs, QUIRKS.md). Measured worst: mbs 5.7e-5, gci_ag 8.7e-9 of the reference peak.
  list(case = "_50k__", bounds = c(mbs = 1e-4, gci_ag = 1e-8))
)
# GCIs that differ in forced-parameter cases: case, number of GCIs in MATLAB's answer, most that may differ.
# Forced syn_pulse GCIs are rounding noise on a flat signal (QUIRKS.md); Linux gcc differs on 57/59, so the
# two short cases assert length while the longer ones retain the existing count bound.
gci_exceptions <- data.frame(
  case = c("arctic_bdl1__med_p0_m1", "syn_pulse__f120_p0_m0", "syn_pulse__f120_p0_m0",
           "syn_pulse__med_p0_m0", "syn_pulse__med_p0_m0", "cresc__f120_p0_m0",
           # Approved by owner 2026-12-07: forced F0 on SVD excerpts at 50 kHz (untabulated rate)
           "h1029_a_50k__f120_p0_m1", "h1029_a_50k__f120_p1_m1", "h1029_phrase_50k__f120_p0_m0",
           "h1029_phrase_50k__f120_p1_m0", "h1029_phrase_50k__f120_p1_m1"),
  n = c(50, 59, 119, 59, 119, 2667, 565, 565, 483, 484, 484),
  differ = c(1, 59, 79, 59, 79, 1, 2, 1, 1, 1, 1)
)
# Notes: Linux and Windows x86_64 gcc produce slightly larger libm/FFT rounding differences than macOS
# arm64; bounds above include those measurements, with the failing cases annotated inline.
# Families add their own objects in helper-bounds-<family>.R, named parity_bounds_<family> (named numeric
# vector) and parity_exceptions_<family> (list like parity_exceptions); no shared file to edit.
all_bounds <- function() {
  e <- environment(all_bounds)
  nm <- grep("^parity_bounds(_|$)", ls(e), value = TRUE)
  unlist(lapply(unname(mget(nm, e)), as.list), recursive = FALSE)
}
all_exceptions <- function() {
  e <- environment(all_bounds)
  nm <- grep("^parity_exceptions(_|$)", ls(e), value = TRUE)
  unlist(unname(mget(nm, e)), recursive = FALSE)
}
expect_bound <- function(actual, expected, output, case = "") {
  tol <- all_bounds()[[output]]
  for (x in all_exceptions()) if (grepl(x$case, case) && output %in% names(x$bounds)) tol <- x$bounds[[output]]
  m <- Mod(as.vector(expected))
  expect_parity(actual, expected, rel = 0, abs = tol * max(0, m[is.finite(m)]), label = paste(case, output))
}
expect_gci <- function(actual, expected, case) {
  x <- gci_exceptions[gci_exceptions$case == case & gci_exceptions$n == length(expected), ]
  if (!nrow(x)) return(expect_parity(actual, expected, rel = 0, abs = 0, label = paste(case, "gci")))
  differ <- if (length(actual) == length(expected)) sum(actual != expected) else Inf
  testthat::expect(isTRUE(differ <= x$differ), sprintf("%s: %s GCIs differ, %d allowed", case, differ, x$differ))
}

# |actual - expected| <= rel * |expected| + abs, with NaN/Inf in the same places
expect_parity <- function(actual, expected, rel = 1e-10, abs = 1e-12,
                          label = deparse(substitute(actual), nlines = 1)) {
  force(label)
  # tools/parity/summary.R sets this option to log what was compared; unset in normal runs
  if (is.function(hook <- getOption("covarepr.parity_hook"))) hook(label, actual, expected, rel, abs)
  shape <- function(x) {
    d <- dim(x)
    if (is.null(d) || (length(d) == 2 && any(d == 1))) length(x) else d
  }
  problem <- NULL
  both_empty <- length(actual) == 0 && length(expected) == 0  # MATLAB [] is 0x0
  if (!both_empty && !identical(as.integer(shape(actual)), as.integer(shape(expected)))) {
    problem <- sprintf("shape %s != %s", toString(shape(actual)), toString(shape(expected)))
  } else if (!identical(as.vector(is.na(actual)), as.vector(is.na(expected)))) {
    problem <- sprintf("NaN positions differ (%d vs %d)", sum(is.na(actual)), sum(is.na(expected)))
  } else {
    ok <- !is.na(expected)
    a <- actual[ok]; e <- expected[ok]
    inf <- is.infinite(Mod(e)) | is.infinite(Mod(a))
    if (!all(a[inf] == e[inf])) {
      problem <- "Inf values differ"
    } else {
      err <- Mod(a[!inf] - e[!inf]); bound <- rel * Mod(e[!inf]) + abs
      if (any(err > bound)) {
        i <- which.max(err - bound)
        problem <- sprintf("%d of %d outside tolerance; worst |diff| %.3g (bound %.3g) at expected %s",
                           sum(err > bound), length(err), err[i], bound[i], format(e[!inf][i]))
      }
    }
  }
  testthat::expect(is.null(problem), sprintf("%s: %s", label, problem))
  invisible(actual)
}

# Reference PCM decoder in base R (no audio package): returns list(x = integer samples, fs, bits, channels)
ref_decode_pcm_wav <- function(path) {
  con <- file(path, "rb"); on.exit(close(con))
  raw <- readBin(con, "raw", file.size(path))
  stopifnot(rawToChar(raw[1:4]) == "RIFF")
  pos <- 13L; fmt <- NULL; data <- NULL
  while (pos + 8L <= length(raw)) {
    id <- rawToChar(raw[pos:(pos + 3L)])
    sz <- readBin(raw[(pos + 4L):(pos + 7L)], "integer", 1L, 4L, endian = "little")
    body <- pos + 8L
    if (id == "fmt ") {
      v <- readBin(raw[body:(body + 15L)], "integer", 8L, 2L, endian = "little", signed = FALSE)
      fmt <- list(ch = v[2], fs = readBin(raw[(body + 4L):(body + 7L)], "integer", 1L, 4L, endian = "little"),
                  bits = v[8])
    } else if (id == "data") {
      data <- raw[body:(body + sz - 1L)]; break
    }
    pos <- body + sz + (sz %% 2L)
  }
  bytes <- fmt$bits %/% 8L
  m <- matrix(as.integer(data), nrow = bytes)
  v <- m[1, ] + 256 * m[2, ]
  if (bytes >= 3L) v <- v + 65536 * m[3, ]
  if (bytes == 4L) v <- v + 16777216 * m[4, ]
  v <- ifelse(v >= 2^(fmt$bits - 1), v - 2^fmt$bits, v)
  list(x = matrix(v, ncol = fmt$ch, byrow = TRUE), fs = fmt$fs, bits = fmt$bits, channels = fmt$ch)
}

# Float64 values of one golden array: raw little-endian .dat, or .rds (two arrays whose raw
# bytes R CMD check flags as an executable; see golden/covarep/PROVENANCE.md).
golden_f64 <- function(path, n) {
  if (grepl("\\.rds$", path)) return(as.numeric(readRDS(path)))
  readBin(path, "double", n = n, size = 8L, endian = "little")
}

# MATLAB COVAREP golden fixtures (tests/testthat/golden/covarep, see PROVENANCE.md there).
# read_golden("vowel_16k", "srh_F0s") -> numeric vector (one dimension is 1) or matrix.
# Complex outputs are stored as <name>_re.dat / <name>_im.dat and come back as one complex array.
read_golden <- function(case, name) {
  dir <- test_path("golden", "covarep", case)
  if (!file.exists(file.path(dir, "manifest.json"))) stop("no golden case '", case, "'", call. = FALSE)
  m <- jsonlite::read_json(file.path(dir, "manifest.json"))
  one <- function(nm) {
    a <- m$arrays[[nm]]
    if (is.null(a)) return(NULL)
    shape <- as.integer(unlist(a$shape))
    v <- golden_f64(file.path(dir, a$file), prod(shape))
    if (length(shape) == 2L && (min(shape) > 1L || shape[1] == 0L)) dim(v) <- shape
    v
  }
  r <- one(name)
  if (!is.null(r)) return(r)
  re <- one(paste0(name, "_re")); im <- one(paste0(name, "_im"))
  if (is.null(re) || is.null(im)) stop("no golden output '", name, "' in case '", case, "'", call. = FALSE)
  complex(real = re, imaginary = im) |> `dim<-`(dim(re))
}
