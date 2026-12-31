#!/usr/bin/env Rscript
#
# MATLAB COVAREP golden fixtures for the covarepr-backed wrappers (test-covarepr-golden.R).
#
# Usage:
#   Rscript tests/testthat/golden/covarep/generate.R            # build inputs, run MATLAB, write fixtures (refuses to overwrite)
#   Rscript tests/testthat/golden/covarep/generate.R --force    # overwrite
#   Rscript tests/testthat/golden/covarep/generate.R --check    # verify md5s + input byte-stability; writes nothing
#   Rscript tests/testthat/golden/covarep/generate.R --check --matlab
#                                                               # additionally re-run MATLAB into a temp dir and
#                                                               # compare every .dat byte for byte
#
# Layout written here: cases/*.wav (synthesised inputs), cases.json, <case>/<name>.dat, <case>/manifest.json.
# Environment: MATLAB (default: the R2025b install used in Task 0), COVAREP_DIR (default ../covarep),
# COVAREPR_DIR (default ../covarepr, read only: only its git hash is recorded).
# Needs jsonlite and the `tools` package; does not need superassp installed.

args  <- commandArgs(trailingOnly = TRUE)
force <- "--force" %in% args
check <- "--check" %in% args
rerun <- "--matlab" %in% args

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]
here     <- normalizePath(dirname(script_file))
pkg_root <- normalizePath(file.path(here, "..", "..", "..", ".."))
rel      <- function(p) sub(paste0("^", pkg_root, "/"), "", p)
md5      <- function(p) unname(tools::md5sum(p))
# Two arrays are stored as .rds: R CMD check's "executable files" heuristic flags the
# raw bytes of a1_8k/creak_pp and vowel_16k/hmpd_f0s. The manifest md5 is always of the
# decoded little-endian float64 bytes, so it equals the md5 of MATLAB's original .dat.
RDS_ARRAYS <- c("a1_8k/creak_pp", "vowel_16k/hmpd_f0s")
array_md5 <- function(p) {
  if (!grepl("\\.rds$", p)) return(md5(p))
  tmp <- tempfile(); on.exit(unlink(tmp))
  writeBin(readRDS(p), tmp, size = 8L, endian = "little")
  md5(tmp)
}
msg      <- function(...) cat(..., "\n", sep = "")
stopifnot(requireNamespace("jsonlite", quietly = TRUE))

covarep_dir  <- normalizePath(Sys.getenv("COVAREP_DIR", file.path(pkg_root, "..", "covarep")))
covarepr_dir <- normalizePath(Sys.getenv("COVAREPR_DIR", file.path(pkg_root, "..", "covarepr")))
matlab_bin   <- Sys.getenv("MATLAB", "/Volumes/Fredrik_Nylen_0705853304/Applications/MATLAB_R2025b.app/bin/matlab")
git_hash <- function(d) trimws(system2("git", c("-C", shQuote(d), "rev-parse", "HEAD"), stdout = TRUE))
COVAREP_PIN <- "5a2be5d"  # pinned MATLAB sources; HEAD of ../covarep differs only by docs (git diff 5a2be5d HEAD -- . ':!rpkg')

samples <- file.path(pkg_root, "inst", "samples", "sustained")

## ------------------------------------------------------------ input signals

read_pcm16 <- function(f) {
  r <- readBin(f, "raw", file.size(f))
  i <- 13L
  while (i < length(r)) {
    id <- rawToChar(r[i:(i + 3L)]); sz <- readBin(r[(i + 4L):(i + 7L)], "integer", 1L, 4L)
    if (id == "data") break
    i <- i + 8L + sz + (sz %% 2L)
  }
  readBin(r[(i + 8L):(i + 7L + sz)], "integer", sz %/% 2L, 2L) / 32768
}

# Windowed-sinc resampler (half width 24 input samples, Hann taper); deterministic.
resample_sinc <- function(x, fs_in, fs_out) {
  ratio <- fs_in / fs_out
  fc <- min(1, 1 / ratio) * 0.95
  n_out <- floor((length(x) - 1) / ratio)
  hw <- 24L
  out <- numeric(n_out)
  for (j in seq_len(n_out)) {
    t <- (j - 1) * ratio + 1
    k <- max(1L, ceiling(t - hw)):min(length(x), floor(t + hw))
    d <- k - t
    h <- fc * sinc(fc * d) * (0.5 + 0.5 * cos(pi * d / hw))
    out[j] <- sum(x[k] * h)
  }
  out
}
sinc <- function(z) ifelse(z == 0, 1, sin(pi * z) / (pi * z))

vowel <- function(fs, f0, n) {
  y <- numeric(n); y[round(seq(1, n, by = fs / f0))] <- 1
  for (f in c(700, 1200, 2600)) {
    th <- 2 * pi * f / fs
    y <- as.numeric(stats::filter(y, c(2 * 0.97 * cos(th), -0.97^2), "recursive"))
  }
  0.9 * y / max(abs(y))
}

make_signals <- function() {
  a1 <- read_pcm16(file.path(samples, "a1.wav"))
  seg <- a1[round(1.5 * 44100):round(3.5 * 44100)]  # voiced part of the vowel (SRH: voiced from ~1 s)
  rs  <- function(fs_out) resample_sinc(seg, 44100, fs_out)
  s <- list()
  s$a1_8k <- list(x = rs(8000)[1:round(0.5 * 8000)], fs = 8000L, bits = 16L)
  s$vowel_12k <- list(x = vowel(12000L, 110, 3600L), fs = 12000L, bits = 24L)
  s$vowel_16k <- list(x = vowel(16000L, 120, 16000L), fs = 16000L, bits = 16L)
  set.seed(2)
  s$noise_16k <- list(x = 0.1 * stats::rnorm(4000L), fs = 16000L, bits = 16L)
  set.seed(3)
  n22 <- round(0.3 * 22050)
  st <- cbind(rs(22050)[1:n22], 0.1 * stats::rnorm(n22))
  s$stereo_22k <- list(x = st, fs = 22050L, bits = 16L)
  # irregular, double-pulsed glottal source around 55 Hz (creak-like); 6000 samples < 10000
  set.seed(4)
  fs <- 8000L; n <- 5600L; pulse <- numeric(n); p <- 20
  k <- 0L
  while (p < n - 40) {
    k <- k + 1L
    pulse[round(p)] <- 1
    if (k %% 3L == 0L) pulse[round(p + 0.3 * fs / 55)] <- 0.7
    p <- p + fs / 55 * (1 + 0.3 * stats::runif(1, -1, 1))
  }
  y <- pulse
  for (f in c(700, 1200, 2600)) {
    th <- 2 * pi * f / fs
    y <- as.numeric(stats::filter(y, c(2 * 0.97 * cos(th), -0.97^2), "recursive"))
  }
  y <- as.numeric(stats::filter(y, 0.8, "recursive"))
  s$creak_8k <- list(x = 0.9 * y / max(abs(y)), fs = fs, bits = 16L)
  s
}

# little-endian PCM WAV (16/24-bit), deterministic bytes
write_wav <- function(path, x, fs, bits) {
  x <- as.matrix(x); nch <- ncol(x)
  q <- 2^(bits - 1)
  v <- matrix(as.integer(pmax(pmin(round(x * q), q - 1), -q)), ncol = nch)
  v <- as.integer(t(v))
  bps <- bits / 8L
  data <- if (bits == 16L) writeBin(v, raw(), size = 2L, endian = "little") else {
    u <- ifelse(v < 0L, v + 2^24, v)
    as.raw(as.vector(rbind(u %% 256, (u %/% 256) %% 256, (u %/% 65536) %% 256)))
  }
  le <- function(val, size) writeBin(as.integer(val), raw(), size = size, endian = "little")
  hdr <- c(charToRaw("RIFF"), le(36L + length(data), 4L), charToRaw("WAVE"), charToRaw("fmt "),
           le(16L, 4L), le(1L, 2L), le(nch, 2L), le(fs, 4L), le(fs * nch * bps, 4L),
           le(nch * bps, 2L), le(bits, 2L), charToRaw("data"), le(length(data), 4L))
  writeBin(c(hdr, data), path)
}

## ------------------------------------------------------------ case table

# Window convention (planning ruling, enforced on both loader routes): samples round(begin*fs)+1 .. round(end*fs).
sample_case <- function(id, file, bits, begin, end, route, env_te = FALSE, light = FALSE, sevq = TRUE) {
  f <- file.path(samples, file)
  fs <- 44100
  list(id = id, file = rel(f), source = rel(f), bits = bits, channels = 1L, fs = fs,
       begin = begin, end = end, first = as.integer(round(begin * fs) + 1),
       last = as.integer(round(end * fs)),
       env_te = env_te, hmpd = FALSE, light = light, sevq = sevq, sevq_creak = FALSE, synth = FALSE, md5 = md5(f))
}
synth_case <- function(id, sig, dir, env_te = FALSE, hmpd = FALSE, light = FALSE, sevq = TRUE, sevq_creak = FALSE) {
  f <- file.path(dir, paste0(id, ".wav"))
  n <- NROW(sig$x)
  list(id = id, file = rel(f), source = rel(f), bits = sig$bits, channels = NCOL(sig$x), fs = sig$fs,
       begin = 0, end = 0, first = 1L, last = as.integer(n), env_te = env_te, hmpd = hmpd, light = light, sevq = sevq, sevq_creak = sevq_creak, synth = TRUE)
}

build_inputs <- function(dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  sg <- make_signals()
  for (id in names(sg)) write_wav(file.path(dir, paste0(id, ".wav")), sg[[id]]$x, sg[[id]]$fs, sg[[id]]$bits)
  cs <- c(
    list(sample_case("a1_win_44k_16", "a1.wav", 16L, 1.5, 1.75, "assp", light = TRUE),
         sample_case("a32b_win_44k_32", "a32b.wav", 32L, 2.0, 2.5, "assp", light = TRUE, sevq = FALSE),
         sample_case("a64b_win_44k_24", "a64b.wav", 24L, 2.0, 2.5, "av", light = TRUE, sevq = FALSE)),
    lapply(names(sg), function(id) synth_case(id, sg[[id]], dir, env_te = id == "vowel_16k", hmpd = id == "vowel_16k", light = id %in% c("stereo_22k", "vowel_12k", "creak_8k"), sevq_creak = id == "creak_8k")))
  names(cs) <- vapply(cs, `[[`, "", "id")
  for (id in names(sg)) cs[[id]]$md5 <- md5(file.path(dir, paste0(id, ".wav")))
  cs
}

cases_dir <- file.path(here, "cases")
fixture_dirs <- function(cs) file.path(here, names(cs))

## ------------------------------------------------------------ check mode

verify_manifests <- function(cs) {
  ok <- TRUE
  for (id in names(cs)) {
    mf <- file.path(here, id, "manifest.json")
    if (!file.exists(mf)) { msg("MISSING manifest ", id); ok <- FALSE; next }
    m <- jsonlite::read_json(mf)
    if (!identical(m$source$md5, md5(file.path(pkg_root, m$source$file)))) { msg("DRIFT source md5 ", id); ok <- FALSE }
    for (nm in names(m$arrays)) {
      p <- file.path(here, id, m$arrays[[nm]]$file)
      if (!file.exists(p) || array_md5(p) != m$arrays[[nm]]$md5) { msg("DRIFT ", id, "/", nm); ok <- FALSE }
    }
    extra <- setdiff(list.files(file.path(here, id), pattern = "\\.(dat|rds)$"),
                     vapply(m$arrays, `[[`, "", "file"))
    if (length(extra)) { msg("UNLISTED ", id, ": ", paste(extra, collapse = ", ")); ok <- FALSE }
  }
  ok
}

if (check) {
  tmp <- file.path(tempdir(), "covarep-inputs")
  cs <- build_inputs(tmp)
  ok <- TRUE
  for (id in names(cs)) if (cs[[id]]$synth) {
    committed <- file.path(cases_dir, paste0(id, ".wav"))
    if (!file.exists(committed) || md5(committed) != md5(file.path(tmp, paste0(id, ".wav")))) {
      msg("DRIFT input wav ", id); ok <- FALSE
    }
  }
  ok <- verify_manifests(cs) && ok
  if (rerun) {
    out <- file.path(tempdir(), "covarep-rerun")
    unlink(out, recursive = TRUE); dir.create(out)
    status <- system2(file.path(here, "run_matlab.sh"), c(shQuote(here), shQuote(out)))
    if (status != 0) stop("MATLAB run failed")
    for (id in names(cs)) for (f in list.files(file.path(out, id), pattern = "\\.dat$")) {
      a <- file.path(here, id, f)
      if (paste0(id, "/", sub("\\.dat$", "", f)) %in% RDS_ARRAYS) a <- sub("\\.dat$", ".rds", a)
      if (!file.exists(a) || array_md5(a) != md5(file.path(out, id, f))) { msg("MATLAB DRIFT ", id, "/", f); ok <- FALSE }
    }
  }
  total <- sum(file.size(list.files(here, recursive = TRUE, full.names = TRUE)))
  msg(sprintf("fixture tree: %.2f MB", total / 1e6))
  if (total > 3.05e6) { msg("TOO BIG"); ok <- FALSE }
  msg(if (ok) "OK: golden fixtures verified" else "FAILED")
  quit(status = if (ok) 0L else 1L)
}

## ------------------------------------------------------------ generate mode

if (!force && any(dir.exists(file.path(here, c("cases", "vowel_16k"))))) {
  stop("fixtures exist; use --force to overwrite or --check to verify")
}
unlink(c(cases_dir, file.path(here, setdiff(list.dirs(here, recursive = FALSE, full.names = FALSE), "rnglog"))),
       recursive = TRUE)
cs <- build_inputs(cases_dir)
jsonlite::write_json(unname(cs), file.path(here, "cases.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)

if (!file.exists(matlab_bin)) stop("MATLAB not found at ", matlab_bin, " (volume mounted? set MATLAB=...)")
log <- file.path(here, "matlab_run.log")
status <- system2(file.path(here, "run_matlab.sh"), c(shQuote(here), shQuote(here)), stdout = log, stderr = log)
if (status != 0) stop("MATLAB run failed (status ", status, "); see ", log)

covarep_head <- git_hash(covarep_dir); covarepr_head <- git_hash(covarepr_dir)
for (id in names(cs)) {
  d <- file.path(here, id)
  sh <- jsonlite::read_json(file.path(d, "shapes.json"))
  arrays <- lapply(names(sh$shapes), function(nm) {
    f <- paste0(nm, ".dat")
    list(file = f, dtype = "float64-le", shape = unlist(sh$shapes[[nm]]), md5 = md5(file.path(d, f)))
  })
  names(arrays) <- names(sh$shapes)
  c0 <- cs[[id]]
  man <- list(
    case = id, matlab = sh$matlab, covarep_pinned = COVAREP_PIN, covarep_checkout = covarep_head,
    covarepr = covarepr_head, layout = "column-major, little-endian float64",
    source = list(file = c0$source, md5 = c0$md5, begin = c0$begin, end = c0$end, first = c0$first, last = c0$last,
                  fs = c0$fs, bits = c0$bits, channels = c0$channels, synth = c0$synth),
    params = sh$params, status = sh$status, arrays = arrays)
  for (nm in names(arrays)) if (paste0(id, "/", nm) %in% RDS_ARRAYS) {
    dat <- file.path(d, arrays[[nm]]$file)
    saveRDS(readBin(dat, "double", n = prod(arrays[[nm]]$shape), size = 8L, endian = "little"),
            sub("\\.dat$", ".rds", dat), version = 2, compress = "xz")
    unlink(dat)
    arrays[[nm]]$file <- sub("\\.dat$", ".rds", arrays[[nm]]$file)
    arrays[[nm]]$container <- "rds"
    man$arrays[[nm]] <- arrays[[nm]]
  }
  jsonlite::write_json(man, file.path(d, "manifest.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)
  unlink(file.path(d, "shapes.json"))
}
msg("wrote ", length(cs), " cases")
