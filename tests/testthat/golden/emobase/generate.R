#!/usr/bin/env Rscript
#
# Reference values for the in-process openSMILE wrappers, produced by the
# SMILExtract command-line tool. The package no longer builds that tool: point
# SMILEXTRACT at a binary built from the same openSMILE sources.
#
# Usage:
#   SMILEXTRACT=/path/to/SMILExtract Rscript tests/testthat/golden/emobase/generate.R
#   ... generate.R --force   # overwrite
#   ... generate.R --check   # report drift, write nothing

args  <- commandArgs(trailingOnly = TRUE)
force <- "--force" %in% args
check <- "--check" %in% args
here  <- normalizePath(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
root  <- normalizePath(file.path(here, "..", "..", "..", ".."))
smile <- Sys.getenv("SMILEXTRACT")
if (!file.exists(smile)) stop("set SMILEXTRACT to a SMILExtract binary")
conf <- function(...) file.path(root, "inst", "opensmile", "config", ...)

# RIFF writer: `x` is a frames x channels integer matrix in units of `bits`.
write_pcm <- function(path, x, rate, bits = 16L) {
  x <- as.matrix(x)
  v <- as.vector(t(x))
  body <- if (is.double(x)) {          # IEEE float, full scale 1
    bits <- 32L
    writeBin(v, raw(), size = 4, endian = "little")
  } else if (bits == 16L) {
    writeBin(as.integer(v), raw(), size = 2, endian = "little")
  } else {
    as.raw(as.vector(rbind(bitwAnd(v, 255L), bitwAnd(bitwShiftR(v, 8), 255L),
                           bitwAnd(bitwShiftR(v, 16), 255L))))
  }
  int <- function(n, size) writeBin(as.integer(n), raw(), size = size, endian = "little")
  block <- ncol(x) * bits %/% 8L
  writeBin(c(charToRaw("RIFF"), int(36L + length(body), 4), charToRaw("WAVEfmt "),
             int(16, 4), int(if (is.double(x)) 3 else 1, 2), int(ncol(x), 2), int(rate, 4), int(rate * block, 4),
             int(block, 2), int(bits, 2), charToRaw("data"), int(length(body), 4), body), path)
  path
}

smilextract <- function(wav, config) {
  out <- tempfile(fileext = ".arff")
  on.exit(unlink(out))
  status <- system2(smile, c("-C", shQuote(config), "-I", shQuote(wav), "-O", shQuote(out),
                             "-instname", "off", "-l", "0"))
  stopifnot(status == 0, file.exists(out))
  l <- readLines(out)
  names <- sub("^@attribute\\s+(\\S+)\\s+.*$", "\\1", grep("^@attribute", l, value = TRUE))
  values <- strsplit(utils::tail(l[nzchar(trimws(l))], 1), ",")[[1]]
  stopifnot(length(names) == length(values))
  keep <- !names %in% c("name", "frameTime", "class")
  data.frame(name = names[keep], value = values[keep])
}

a1 <- file.path(root, "inst", "samples", "sustained", "a1.wav")
# 16-bit source: s32 / 65536 recovers the stored integers exactly
s <- as.integer(av::read_audio_bin(a1) / 65536)

work <- file.path(tempdir(), "opensmile-gold")
unlink(work, recursive = TRUE)
dir.create(work)
mono16 <- s[40001:72000]
fixtures <- c(
  write_pcm(file.path(work, "stereo16k.wav"), cbind(s[40001:56000], rev(s[40001:56000])), 16000),
  write_pcm(file.path(work, "pcm24.wav"),
            s[40001:84100] * 256L + as.integer((seq_len(44100) * 37) %% 256 - 128), 44100, 24L),
  write_pcm(file.path(work, "mono16k_2s.wav"), mono16, 16000),
  write_pcm(file.path(work, "float32.wav"), s[40001:84100] / 65536, 44100))
window <- write_pcm(tempfile(fileext = ".wav"), s[44101:88201], 44100)
long   <- write_pcm(tempfile(fileext = ".wav"), rep(mono16, 5), 16000)

emobase <- conf("emobase", "emobase.conf")
cases <- list(
  a1           = smilextract(a1, emobase),
  a1_1to2      = smilextract(window, emobase),
  stereo16k    = smilextract(fixtures[1], emobase),
  pcm24        = smilextract(fixtures[2], emobase),
  float32      = smilextract(fixtures[4], emobase),
  gemaps_long  = smilextract(long, conf("gemaps", "v01b", "GeMAPSv01b.conf")),
  egemaps_long = smilextract(long, conf("egemaps", "v02", "eGeMAPSv02.conf")),
  compare_long = smilextract(long, conf("compare16", "ComParE_2016.conf")))
for (n in names(cases)) {
  utils::write.csv(cases[[n]], file.path(work, paste0(n, ".csv")), row.names = FALSE)
  cat(n, nrow(cases[[n]]), "values\n")
}

made <- list.files(work, full.names = TRUE)
dest <- file.path(here, basename(made))
if (check) {
  same <- file.exists(dest) & unname(tools::md5sum(made)) == unname(tools::md5sum(dest))
  if (!all(same)) { cat("DRIFT:", basename(made)[!same], "\n"); quit(status = 1) }
  cat("no differences\n")
} else {
  if (!force && any(file.exists(dest))) stop("fixtures exist; use --force")
  file.copy(made, dest, overwrite = TRUE)
}
