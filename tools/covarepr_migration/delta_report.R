#!/usr/bin/env Rscript
# Task 12 migration delta report driver (characterisation, not a gate).
#
# Compares the OLD superassp (v3.3.1, pure-R/C++ ports) and the NEW covarepr-backed wrappers against
# the MATLAB COVAREP goldens in tests/testthat/golden/covarep, and times both builds (-O2 installs).
# Nothing is written into the repo or into ../covarepr; everything goes to <out_dir>.
#
# Usage (from the worktree root):
#   Rscript tools/covarepr_migration/delta_report.R all <out_dir> <lib_old> <lib_new>
#   Rscript tools/covarepr_migration/delta_report.R <stage> <out_dir> <lib_old> <lib_new>
# stages (each runs in its own R process; old and new are never loaded together):
#   prep     write one polarity-corrected 32-bit mono wav per case (input shared by old and new)
#   matlab   MATLAB creak on the long file (skipped if MATLAB is missing; MATLAB env var overrides the path)
#   old|new  run every in-scope function over every case with that library -> <out_dir>/res_<tag>.rds
#   metrics  compare both result sets with the goldens -> <out_dir>/tables.md, metrics.rds
#   timing   bench::mark, single thread, 4 s file, one process per library -> <out_dir>/timing_<tag>.rds
# MATLAB: set the MATLAB env var to the matlab binary (default is this machine's R2025b path); covarep checkout expected at <root>/../covarep.
# <lib_old>/<lib_new> are libraries holding superassp 3.3.1 (git 4f562d52) and this worktree (R CMD INSTALL
# from `git archive`, so objects are -O2, not the -O0 of devtools::load_all()).
args <- commandArgs(trailingOnly = TRUE)
stage <- if (length(args)) args[1] else stop("usage: delta_report.R <stage> <out_dir> <lib_old> <lib_new>")
out <- normalizePath(args[2], mustWork = FALSE); lib_old <- args[3]; lib_new <- args[4]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
root <- normalizePath(Sys.getenv("SUPERASSP_ROOT", getwd()))
gdir <- file.path(root, "tests", "testthat", "golden", "covarep")
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))

if (stage == "all") {
  run <- function(...) {
    st <- system2("Rscript", c(shQuote(script), ..., shQuote(out), shQuote(lib_old), shQuote(lib_new)),
                  env = c(paste0("SUPERASSP_ROOT=", root)))
    if (st != 0) warning("stage failed: ", paste(..., collapse = " "))
  }
  for (s in c("prep", "matlab", "old", "new", "metrics", "timing")) run(s)
  quit(save = "no")
}

# ---------- shared helpers ----------
read_golden <- function(case, name) {
  dir <- file.path(gdir, case)
  m <- jsonlite::read_json(file.path(dir, "manifest.json"))
  one <- function(nm) {
    a <- m$arrays[[nm]]; if (is.null(a)) return(NULL)
    shape <- as.integer(unlist(a$shape))
    v <- if (grepl("\\.rds$", a$file)) as.numeric(readRDS(file.path(dir, a$file))) else readBin(file.path(dir, a$file), "double", n = prod(shape), size = 8L, endian = "little")
    if (length(shape) == 2L && (min(shape) > 1L || shape[1] == 0L)) dim(v) <- shape
    v
  }
  r <- one(name); if (!is.null(r)) return(r)
  re <- one(paste0(name, "_re")); im <- one(paste0(name, "_im"))
  if (is.null(re) || is.null(im)) stop("no golden '", name, "' in ", case)
  complex(real = re, imaginary = im) |> `dim<-`(dim(re))
}
gold <- function(case, name) tryCatch(read_golden(case, name), error = function(e) NULL)
cases_tbl <- jsonlite::read_json(file.path(gdir, "cases.json"))
case_ids <- vapply(cases_tbl, function(c) c$id, "")
case_source <- function(id) {
  m <- jsonlite::read_json(file.path(gdir, id, "manifest.json"))
  f <- m$source$file
  src <- if (isTRUE(m$source$synth)) file.path(gdir, "cases", basename(f)) else file.path(root, f)
  list(file = src, begin = m$source$begin, end = m$source$end, fs = m$source$fs)
}
write_wav32 <- function(path, x, fs) {
  v <- as.integer(pmin(pmax(round(x * 2^31), -2^31), 2^31 - 1)); n <- length(v)
  con <- file(path, "wb"); on.exit(close(con))
  writeBin(charToRaw("RIFF"), con); writeBin(as.integer(36L + 4L * n), con, size = 4L)
  writeBin(charToRaw("WAVEfmt "), con); writeBin(16L, con, size = 4L)
  writeBin(c(1L, 1L), con, size = 2L); writeBin(c(as.integer(fs), as.integer(fs * 4L)), con, size = 4L)
  writeBin(c(4L, 32L), con, size = 2L)
  writeBin(charToRaw("data"), con); writeBin(as.integer(4L * n), con, size = 4L)
  writeBin(v, con, size = 4L)
}
wdir <- file.path(out, "wav"); dir.create(wdir, showWarnings = FALSE)
corr_path <- function(id) file.path(wdir, paste0(id, "_corr.wav"))
LONG <- "a1_full_44k"  # whole a1.wav (4 s, 44.1 kHz), creak-only long case
sample_a1 <- file.path(root, "inst", "samples", "sustained", "a1.wav")
quiet <- function(expr) {
  w <- character()
  v <- withCallingHandlers(tryCatch(expr, error = function(e) structure(list(error = conditionMessage(e)), class = "run_error")),
                           warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  list(value = v, warnings = unique(w))
}
use_lib <- function(lib) { .libPaths(c(lib, .libPaths())); suppressMessages(library(superassp, lib.loc = lib)) }
rms <- function(x) sqrt(mean(x^2))

# ---------- stage: prep ----------
if (stage == "prep") {
  use_lib(lib_new)
  info <- list()
  for (id in c(case_ids, LONG)) {
    if (id == LONG) { src <- list(file = sample_a1, begin = 0, end = 0); pol <- NA } else {
      src <- case_source(id); pol <- as.numeric(read_golden(id, "polarity"))
    }
    w <- suppressWarnings(superassp:::.cvp_load_wave(src$file, src$begin, src$end, fn = "t"))
    if (id == LONG) pol <- suppressWarnings(lst_polarity(src$file, verbose = FALSE)$polarity)
    write_wav32(corr_path(id), pol * w$x, w$fs)
    info[[id]] <- list(src = src, polarity = pol, fs = w$fs, n = length(w$x))
  }
  saveRDS(info, file.path(out, "cases_info.rds"))
  cat("prep: wrote", length(info), "corrected wavs to", wdir, "\n"); quit(save = "no")
}

# ---------- stage: matlab (long creak reference) ----------
if (stage == "matlab") {
  info <- readRDS(file.path(out, "cases_info.rds"))
  matlab <- Sys.getenv("MATLAB", "/Volumes/Fredrik_Nylen_0705853304/Applications/MATLAB_R2025b.app/bin/matlab")
  covarep <- normalizePath(file.path(root, "..", "covarep"), mustWork = FALSE)
  if (!file.exists(matlab) || !dir.exists(covarep)) { cat("matlab: not available, long MATLAB reference skipped\n"); quit(save = "no") }
  mdir <- file.path(out, "matlab_long"); dir.create(mdir, showWarnings = FALSE)
  writeLines(c(
    "function long_creak(wavfile, outdir)",
    "warning('off','all');",
    "[x, fs] = audioread(wavfile); x = x(:,1);",
    "t0 = tic; [pp, bn] = detect_creaky_voice(x, fs);",
    "fprintf('creak %d samples %.1fs\\n', numel(x), toc(t0));",
    "w = @(n, v) fwrite(fopen(fullfile(outdir, n), 'w'), v(:), 'double');",
    "w('creak_pp.bin', pp); w('creak_bin.bin', bn); w('shape.bin', [size(pp) size(bn)]);",
    "fclose('all');", "end"), file.path(mdir, "long_creak.m"))
  cmd <- sprintf("cd('%s'); run('startup.m'); addpath('%s'); long_creak('%s','%s')", covarep, mdir, corr_path(LONG), mdir)
  st <- system2("perl", c("-e", shQuote("alarm shift; exec @ARGV"), "1200", shQuote(matlab), "-nodesktop", "-nojvm", "-batch", shQuote(cmd)),
                stdin = "/dev/null")
  cat("matlab long creak exit status", st, "\n"); quit(save = "no")
}

# ---------- stage: old / new ----------
if (stage %in% c("old", "new")) {
  lib <- if (stage == "old") lib_old else lib_new
  use_lib(lib)
  ver <- as.character(packageVersion("superassp", lib.loc = lib))
  cat("running", stage, "superassp", ver, "\n")
  info <- readRDS(file.path(out, "cases_info.rds"))
  F <- function(n) tryCatch(getExportedValue("superassp", n), error = function(e) NULL)
  call <- function(fn, file, ..., begin = NULL, end = NULL) {
    f <- F(fn); if (is.null(f)) return(list(value = structure(list(error = "function not exported"), class = "run_error"), warnings = character()))
    a <- c(list(file), if (!is.null(begin)) list(beginTime = begin, endTime = end), list(...),
           if ("toFile" %in% names(formals(f))) list(toFile = FALSE), list(verbose = FALSE))
    set.seed(1)
    t0 <- proc.time()[["elapsed"]]; r <- quiet(do.call(f, a)); r$elapsed <- proc.time()[["elapsed"]] - t0; r
  }
  res <- list()
  for (id in names(info)) {
    cw <- corr_path(id); r <- list()
    if (id != LONG) r$polarity <- call("lst_polarity", info[[id]]$src$file, begin = info[[id]]$src$begin, end = info[[id]]$src$end)
    if (id != LONG) {
      r$srh <- call("trk_pitch_srh", cw)
      r$gci <- call("lst_covarep_gci_sedreams", cw)
      r$iaif <- call("trk_covarep_iaif", cw)
      if (stage == "new") r$iaif_ola <- call("trk_covarep_iaif", cw, method = "ola")
      r$vq <- call("lst_covarep_vq", cw)
      r$vq_gci <- call("trk_covarep_vq_gci", cw)
      r$peakslope <- call("trk_peakslope", cw)
      r$vad <- call("trk_covarep_vad_drugman", cw)
      r$cgdzp <- call("trk_formant_cgdzp", cw)
    }
    if (id == LONG) r$vad <- call("trk_covarep_vad_drugman", cw)
    # v2: env_te (MCEP chain), mdq, gci_se_vq run on the ORIGINAL window (they apply polarity themselves)
    if (stage == "new" && id != LONG) {
      sc <- info[[id]]$src
      r$env_te_full <- call("trk_covarep_env_te", sc$file, begin = sc$begin, end = sc$end)
      if (id %in% c("a1_8k", "a1_win_44k_16", "creak_8k", "stereo_22k", "vowel_12k", "vowel_16k")) {
        r$mdq <- call("trk_covarep_mdq", sc$file, begin = sc$begin, end = sc$end)
        r$gci_sevq <- call("trk_covarep_gci_se_vq", sc$file, begin = sc$begin, end = sc$end)
      }
    }
    r$creak <- call("trk_covarep_creak", cw)
    if (stage == "new") r$creak_noseg <- call("trk_covarep_creak", cw, segment = FALSE)
    if (id == "vowel_16k") {
      r$hmpd <- call("trk_hmpd", cw)
      r$env_te <- call("trk_covarep_env_te", cw)
      if (stage == "new") {
        u <- read_golden("vowel_16k", "hmpd_u"); pos <- 0
        replay <- function(n, min = 0, max = 1) { v <- u[pos + seq_len(n)]; pos <<- pos + n; v }
        r$hmpd_replay <- testthat::with_mocked_bindings(call("trk_hmpd", cw), runif = replay, .package = "stats")
        r$hmpd_replay$draws <- c(consumed = pos, golden = length(u))
      }
    }
    res[[id]] <- r
    cat(" ", id, "done\n")
  }
  saveRDS(list(version = ver, res = res), file.path(out, paste0("res_", stage, ".rds")))
  quit(save = "no")
}

# ---------- stage: timing ----------
if (stage == "timing") {
  for (tag in strsplit(Sys.getenv("TAGS", "old,new"), ",")[[1]]) {  # v2: TAGS=new times only the new library
    lib <- if (tag == "old") lib_old else lib_new
    if (file.exists(file.path(out, paste0("timing_", tag, ".rds"))) && !nzchar(Sys.getenv("RETIME"))) next  # RETIME=1 forces
    f <- file.path(out, paste0("timing_", tag, ".R"))
    writeLines(c(
      "Sys.setenv(OMP_NUM_THREADS = '1', OPENBLAS_NUM_THREADS = '1', VECLIB_MAXIMUM_THREADS = '1'); options(mc.cores = 1L)",
      sprintf(".libPaths(c('%s', .libPaths())); suppressMessages(library(superassp, lib.loc = '%s'))", lib, lib),
      sprintf("wav <- '%s'", sample_a1),
      "fns <- c('lst_polarity','trk_pitch_srh','lst_covarep_gci_sedreams','trk_covarep_iaif','lst_covarep_vq','trk_covarep_vq_gci',",
      "         'trk_peakslope','trk_covarep_creak','trk_covarep_vad_drugman','trk_formant_cgdzp','trk_hmpd','trk_covarep_env_te','trk_covarep_mdq','trk_covarep_gci_se_vq')",
      "rows <- lapply(fns, function(n) {",
      "  f <- getExportedValue('superassp', n); a <- list(wav, verbose = FALSE)",
      "  if ('toFile' %in% names(formals(f))) a$toFile <- FALSE",
      "  if ('parallel' %in% names(formals(f))) a$parallel <- FALSE",
      "  run <- function() suppressWarnings(do.call(f, a))",
      "  t0 <- system.time(run())[['elapsed']]  # warm-up (model loads, once-per-session warnings)",
      "  k <- if (t0 < 20) 7L else if (t0 < 200) 3L else 1L  # v2: >= 3 timed runs unless one call takes minutes",
      "  t <- vapply(seq_len(k), function(i) system.time(run())[['elapsed']], 0)",
      "  b <- if (k > 1L) tryCatch(bench::mark(run(), iterations = k, check = FALSE, memory = FALSE), error = function(e) NULL)",
      "  data.frame(fn = n, warmup_s = t0, median_s = if (is.null(b)) median(t) else as.numeric(b$median), min_s = if (is.null(b)) min(t) else as.numeric(b$min),",
      "             systime_median_s = median(t), iterations = k, timer = if (is.null(b)) 'system.time' else 'bench::mark')",
      "})",
      "cat('covarepr.threads option:', format(getOption('covarepr.threads')), '(NULL = package default)\\n'); print(sessionInfo()$R.version$version.string)",
      sprintf("saveRDS(do.call(rbind, rows), '%s')", file.path(out, paste0("timing_", tag, ".rds")))), f)
    st <- system2("Rscript", shQuote(f)); cat("timing", tag, "exit", st, "\n")
  }
  quit(save = "no")
}

# ---------- stage: metrics ----------
stopifnot(stage == "metrics")
use_lib(lib_new)  # only for internal helpers (.vqg_interpolate_gci_values); old results come from RDS
old <- if (file.exists(file.path(out, "res_old.rds"))) readRDS(file.path(out, "res_old.rds")) else list(version = NA, res = list())  # v2: old results not re-run (unchanged, see v1 report)
new <- readRDS(file.path(out, "res_new.rds"))
info <- readRDS(file.path(out, "cases_info.rds"))
ok <- function(r) !is.null(r) && !inherits(r$value, "run_error") && !is.null(r$value)
err_of <- function(r) if (is.null(r)) "not run" else if (inherits(r$value, "run_error")) r$value$error else if (is.null(r$value)) "NULL result" else ""
tr <- function(o, nm) as.numeric(o[[nm]])
nn <- function(t_ref, t_c, tol) vapply(t_ref, function(t) { d <- abs(t_c - t); j <- which.min(d); if (length(j) && d[j] <= tol) j else NA_integer_ }, 1L)
ctime <- function(o, n, mode, ref_t1 = 0, hop = 0.01) {
  if (mode == "attr") attr(o, "startTime") + (seq_len(n) - 1) / attr(o, "sampleRate") else ref_t1 + (seq_len(n) - 1) * hop
}
f3 <- function(x, d = 3) ifelse(is.na(x), "NA", formatC(x, format = "g", digits = d))
rows <- list()
add <- function(fn, case, ver, ...) rows[[length(rows) + 1]] <<- c(list(fn = fn, case = case, ver = ver), list(...))
fail_row <- function(fn, case, ver, r) add(fn, case, ver, status = err_of(r))
sides <- list(old = old$res, new = new$res)

for (id in case_ids) {
  gp <- as.numeric(gold(id, "polarity")); fs <- info[[id]]$fs
  for (v in names(sides)) {
    R <- sides[[v]][[id]]
    # polarity
    r <- R$polarity
    if (ok(r)) add("polarity", id, v, agree = as.integer(r$value$polarity) == gp, got = as.integer(r$value$polarity), ref = gp) else fail_row("polarity", id, v, r)
    # SRH
    r <- R$srh; ref_f0 <- gold(id, "srh_F0s"); ref_v <- gold(id, "srh_VUV"); ref_t <- gold(id, "srh_time")
    if (ok(r) && !is.null(ref_t)) {
      o <- r$value; n <- length(o$f0); tc <- ctime(o, n, "attr"); m <- nn(ref_t, tc, median(diff(ref_t)) / 2)
      k <- !is.na(m); vc <- as.numeric(o$vad)[m[k]] > 0.5; vr <- ref_v[k] > 0.5; fc <- as.numeric(o$f0)[m[k]]
      both <- vc & vr
      add("srh", id, v, n_c = n, n_ref = length(ref_t), matched = sum(k),
          vuv_dis_pct = 100 * mean(vc != vr), gross_pct = if (any(both)) 100 * mean(abs(fc[both] - ref_f0[k][both]) > 0.2 * ref_f0[k][both]) else NA_real_,
          n_both_voiced = sum(both))
    } else fail_row("srh", id, v, r)
    # GCI
    r <- R$gci; g <- gold(id, "gci")
    if (!is.null(g) && ok(r)) {
      tc <- sort(unlist(r$value$gci_times)); tr_ <- g / fs
      d <- vapply(tr_, function(t) min(abs(tc - t)), 0) * 1000
      add("gci", id, v, n_c = length(tc), n_ref = length(g), med_ms = median(d), max_ms = max(d), miss_gt1ms = sum(d > 1))
    } else if (!is.null(g)) fail_row("gci", id, v, r) else add("gci", id, v, status = paste0("MATLAB gci failed; ", v, ": ", if (ok(r)) paste(r$value$n_gcis, "GCIs") else err_of(r)))
    # IAIF
    gg <- gold(id, "iaif_gci_g"); gd <- gold(id, "iaif_gci_gd")
    r <- R$iaif
    if (!is.null(gg) && ok(r)) {
      o <- r$value; cg <- tr(o, "glottal_flow"); cd <- tr(o, "glottal_derivative"); n <- min(length(cg), length(gg))
      gain <- function(c, rr) sum(c * rr) / sum(c * c)
      add("iaif", id, v, n_c = length(cg), n_ref = length(gg), nrms_g = rms(cg[1:n] - gg[1:n]) / rms(gg[1:n]),
          nrms_gd = rms(cd[1:n] - gd[1:n]) / rms(gd[1:n]),
          nrms_g_gain = { a <- gain(cg[1:n], gg[1:n]); rms(a * cg[1:n] - gg[1:n]) / rms(gg[1:n]) }, gain_g = gain(cg[1:n], gg[1:n]))
    } else if (!is.null(gg)) fail_row("iaif", id, v, r) else add("iaif", id, v, status = "no MATLAB iaif_gci (fewer than 2 GCIs)")
    if (v == "new") {
      og <- gold(id, "iaif_ola_g"); od <- gold(id, "iaif_ola_gd"); r <- R$iaif_ola
      if (!is.null(og) && !is.null(od) && ok(r)) {
        cg <- tr(r$value, "glottal_flow"); cd <- tr(r$value, "glottal_derivative"); n <- min(length(cg), length(og))
        add("iaif_ola", id, v, n_c = length(cg), n_ref = length(og), nrms_g = rms(cg[1:n] - og[1:n]) / rms(og[1:n]), nrms_gd = rms(cd[1:n] - od[1:n]) / rms(od[1:n]))
      }
    }
    # VQ summary + per-GCI tracks
    vq <- lapply(c("NAQ", "QOQ", "H1H2", "HRF", "PSP"), function(nm) gold(id, paste0("vq_", nm)))
    if (!is.null(gg) && !is.null(vq[[1]])) {
      vq <- lapply(vq, function(m) matrix(m, ncol = 2L)[, 2]); names(vq) <- c("NAQ", "QOQ", "H1_H2", "HRF", "PSP")
      med <- function(x) { x <- x[is.finite(x) & x != 0]; if (length(x)) median(x) else NA_real_ }
      e <- c(glottal_flow_max = max(gg), glottal_flow_min = min(gg), glottal_derivative_peak = max(abs(gd)), vapply(vq, med, 0))
      r <- R$vq
      if (ok(r)) {
        c_ <- unlist(r$value)[names(e)]; rel <- abs(c_ - e) / abs(e)
        add("vq", id, v, max_rel_vq = if (all(is.na(rel[4:8]))) NA_real_ else max(rel[4:8], na.rm = TRUE), n_na_vq = sum(is.na(c_[4:8])), n_na_ref = sum(is.na(e[4:8])),
            rel_gf_max = rel[[1]], rel_gd_peak = rel[[3]], rel_fields = list(rel))
      } else fail_row("vq", id, v, r)
      r <- R$vq_gci; gci <- gold(id, "gci"); n <- length(gg)
      if (ok(r) && !is.null(gci)) {
        frames <- (0:(ceiling(n / round(0.01 * fs)) - 1)) * 10 / 1000
        ex <- lapply(vq, function(vv) superassp:::.vqg_interpolate_gci_values(gci / fs, vv, frames, fs))
        nm <- c(NAQ = "naq", QOQ = "qoq", H1_H2 = "h1h2", HRF = "hrf", PSP = "psp")
        errs <- vapply(names(nm), function(k) { cc <- tr(r$value, nm[[k]]); xx <- ex[[k]]; m <- min(length(cc), length(xx))
          d <- abs(cc[1:m] - xx[1:m]); s <- max(abs(xx[is.finite(xx)]), na.rm = TRUE); if (all(is.na(d))) NA_real_ else max(d, na.rm = TRUE) / s }, 0)
        add("vq_gci", id, v, n_c = length(tr(r$value, "naq")), n_ref = length(frames), max_nerr = max(errs, na.rm = TRUE), med_nerr = median(errs, na.rm = TRUE))
      } else fail_row("vq_gci", id, v, r)
    } else { add("vq", id, v, status = "no MATLAB VQ (no iaif_gci)"); add("vq_gci", id, v, status = "no MATLAB VQ (no iaif_gci)") }
    # peakslope
    r <- R$peakslope; g <- gold(id, "peakslope")
    if (ok(r) && !is.null(g)) {
      n <- length(g) / 2; ref_t <- g[1:n]; ref_s <- g[n + 1:n]; o <- r$value; nc <- length(o$peakslope)
      tc <- ctime(o, nc, "attr"); m <- nn(ref_t, tc, 0.005); k <- !is.na(m); cs <- as.numeric(o$peakslope)[m[k]]
      add("peakslope", id, v, n_c = nc, n_ref = n, matched = sum(k), max_nerr = max(abs(cs - ref_s[k])) / max(abs(ref_s)),
          max_abs = max(abs(cs - ref_s[k])))
    } else if (!is.null(g)) fail_row("peakslope", id, v, r)
    # creak
    gp_ <- gold(id, "creak_pp"); gb <- gold(id, "creak_bin")
    creak_row <- function(r, ver, nm) {
      if (ok(r) && !is.null(gp_)) {
        o <- r$value; n <- length(o$creak_bin); ref_t <- gp_[, 2] / fs
        tc <- ctime(o, n, if (ver == "new") "attr" else "assume", ref_t1 = ref_t[1], hop = 0.01)
        m <- nn(ref_t, tc, 0.005); k <- !is.na(m)
        # frame-grid sensitivity: best decision agreement over index shifts of +/-3 frames (old time axis is not recoverable)
        lagagree <- vapply(-3:3, function(L) { j <- seq_len(nrow(gp_)) + L; v <- j >= 1 & j <= n; if (!any(v)) NA_real_ else 100 * mean(as.numeric(o$creak_bin)[j[v]] == gb[v, 1]) }, 0)
        add(nm, id, ver, n_c = n, n_ref = nrow(gp_), matched = sum(k), bin_agree_pct = 100 * mean(as.numeric(o$creak_bin)[m[k]] == gb[k, 1]),
            bestlag_pct = max(lagagree, na.rm = TRUE), bestlag = c(-3:3)[which.max(lagagree)],
            pp_mae = mean(abs(as.numeric(o$creak_pp)[m[k]] - gp_[k, 1])), pp_max = max(abs(as.numeric(o$creak_pp)[m[k]] - gp_[k, 1])))
      } else if (is.null(gp_)) add(nm, id, ver, status = "no MATLAB creak output") else fail_row(nm, id, ver, r)
    }
    creak_row(R$creak, v, "creak")
    if (v == "new" && info[[id]]$n >= 10000) creak_row(R$creak_noseg, v, "creak_noseg")
    # VAD
    r <- R$vad; ref_t <- gold(id, "vad_t")
    if (ok(r) && !is.null(ref_t)) {
      o <- r$value; n <- length(o$vad_final)
      tc <- ctime(o, n, if (v == "new") "attr" else "assume", ref_t1 = ref_t[1], hop = 0.005)
      m <- nn(ref_t, tc, median(diff(ref_t)) / 2); k <- !is.na(m)
      mae <- vapply(c("vad_final", "vad_mfcc", "vad_sadjadi", "vad_new"), function(nm) mean(abs(as.numeric(o[[nm]])[m[k]] - as.numeric(gold(id, nm))[k])), 0)
      add("vad", id, v, n_c = n, n_ref = length(ref_t), matched = sum(k), mae_final = mae[[1]], mae_mfcc = mae[[2]], mae_sadjadi = mae[[3]], mae_new = mae[[4]])
    } else fail_row("vad", id, v, r)
    # CGDZP
    r <- R$cgdzp; ref_t <- gold(id, "cgdzp_t"); ef <- gold(id, "cgdzp_formants")
    if (ok(r) && !is.null(ref_t)) {
      ef <- matrix(ef, nrow = length(ref_t)); o <- r$value; n <- length(o$F1)
      tc <- ctime(o, n, if (v == "new") "attr" else "assume", ref_t1 = ref_t[1], hop = 0.01)
      m <- nn(ref_t, tc, 0.005); k <- !is.na(m)
      cf <- sapply(1:5, function(i) as.numeric(o[[paste0("F", i)]])[m[k]]); d <- abs(cf - ef[k, , drop = FALSE])
      add("cgdzp", id, v, n_c = n, n_ref = length(ref_t), matched = sum(k), med_abs_hz = median(d, na.rm = TRUE), p90_abs_hz = unname(quantile(d, 0.9, na.rm = TRUE)),
          exact_pct = 100 * mean(d == 0, na.rm = TRUE))
    } else fail_row("cgdzp", id, v, r)
  }
}
# long-file creak: a1_full_44k via a MATLAB single call (no 44.1 kHz long golden exists in the committed set)
lp <- file.path(out, "matlab_long")
long_ref <- if (file.exists(file.path(lp, "shape.bin"))) {
  sh <- readBin(file.path(lp, "shape.bin"), "double", 4, size = 8)
  list(pp = matrix(readBin(file.path(lp, "creak_pp.bin"), "double", sh[1] * sh[2], size = 8), ncol = sh[2]),
       bn = matrix(readBin(file.path(lp, "creak_bin.bin"), "double", sh[3] * sh[4], size = 8), ncol = sh[4]))
}
if (!is.null(long_ref)) {
  fs <- info[[LONG]]$fs; ref_t <- long_ref$pp[, 2] / fs
  for (v in names(sides)) for (nm in c("creak", if (v == "new") "creak_noseg")) {
    r <- sides[[v]][[LONG]][[nm]]
    if (!ok(r)) { add(nm, LONG, v, status = err_of(r)); next }
    o <- r$value; n <- length(o$creak_bin)
    tc <- ctime(o, n, if (v == "new") "attr" else "assume", ref_t1 = ref_t[1], hop = 0.01)
    m <- nn(ref_t, tc, 0.005); k <- !is.na(m)
    lagagree <- vapply(-3:3, function(L) { j <- seq_len(nrow(long_ref$pp)) + L; vv <- j >= 1 & j <= n; if (!any(vv)) NA_real_ else 100 * mean(as.numeric(o$creak_bin)[j[vv]] == long_ref$bn[vv, 1]) }, 0)
    add(nm, LONG, v, n_c = n, n_ref = nrow(long_ref$pp), matched = sum(k), bin_agree_pct = 100 * mean(as.numeric(o$creak_bin)[m[k]] == long_ref$bn[k, 1]),
        bestlag_pct = max(lagagree, na.rm = TRUE), bestlag = c(-3:3)[which.max(lagagree)],
        pp_mae = mean(abs(as.numeric(o$creak_pp)[m[k]] - long_ref$pp[k, 1])), pp_max = max(abs(as.numeric(o$creak_pp)[m[k]] - long_ref$pp[k, 1])))
  }
}
# VAD on the long file: no long MATLAB golden; new (== MATLAB on the short cases) is the proxy reference
{
  ro <- old$res[[LONG]]$vad; rn <- new$res[[LONG]]$vad
  if (ok(ro) && ok(rn)) {
    on <- rn$value; oo <- ro$value; nn_ <- length(on$vad_final); tn_ <- ctime(on, nn_, "attr")
    to_ <- tn_[1] + (seq_along(oo$vad_final) - 1) * 0.005; m <- nn(tn_, to_, 0.0025); k <- !is.na(m)
    mae <- vapply(c("vad_final", "vad_mfcc", "vad_sadjadi", "vad_new"), function(nm) mean(abs(as.numeric(oo[[nm]])[m[k]] - as.numeric(on[[nm]])[k])), 0)
    add("vad_long_proxy", LONG, "old", n_c = length(oo$vad_final), n_ref = nn_, matched = sum(k), mae_final = mae[[1]], mae_mfcc = mae[[2]], mae_sadjadi = mae[[3]], mae_new = mae[[4]])
  }
}
# HMPD (vowel_16k only)
id <- "vowel_16k"; f0s <- gold(id, "hmpd_f0s")
hm <- function(o, ver, nm) {
  e <- list(ae = gold(id, "hmpd_AE"), pdm = gold(id, "hmpd_PDM"), pdd = gold(id, "hmpd_PDD"))
  if (!ok(o)) return(add(nm, id, ver, status = err_of(o)))
  o <- o$value; shp <- vapply(c("ae", "pdm", "pdd"), function(k) paste(dim(o[[k]]), collapse = "x"), "")
  eshp <- vapply(e, function(m) paste(dim(m), collapse = "x"), "")
  if (!identical(unname(shp), unname(eshp))) return(add(nm, id, ver, status = sprintf("not comparable: dims ae/pdm/pdd %s vs MATLAB %s", paste(shp, collapse = " "), paste(eshp, collapse = " "))))
  n <- nrow(f0s); d <- o$pdm - e$pdm; inn <- 10:(n - 9)
  add(nm, id, ver, f0_max_abs = max(abs(tr(o, "f0") - f0s[, 2])), ae_nerr = max(abs(o$ae - e$ae)) / max(abs(e$ae)),
      pdm_mod2pi_max = max(abs(d - round(d / 2 / pi) * 2 * pi)), pdd_interior_nerr = max(abs(o$pdd[inn, ] - e$pdd[inn, ])) / max(abs(e$pdd[inn, ])),
      pdd_all_finite = all(is.finite(o$pdd)))
}
hm(old$res[[id]]$hmpd, "old", "hmpd"); hm(new$res[[id]]$hmpd, "new", "hmpd (seed 1)"); hm(new$res[[id]]$hmpd_replay, "new", "hmpd (MATLAB draws replayed)")
# v2: end-to-end MATLAB comparisons for env_te (mcep golden), mdq and gci_se_vq (sevq_mdq golden)
for (id in case_ids) {
  r <- new$res[[id]]$env_te_full; e <- gold(id, "mcep")
  if (ok(r) && !is.null(e)) { g <- unclass(r$value)$mcep
    add("env_te", id, "new", n_c = nrow(g), n_ref = nrow(e), max_abs = if (identical(dim(g), dim(e))) max(abs(g - e)) else NA_real_)
  } else add("env_te", id, "new", status = if (is.null(e)) "no golden" else err_of(r))
  e <- gold(id, "sevq_mdq")
  if (!is.null(new$res[[id]]$mdq) || !is.null(new$res[[id]]$gci_sevq)) {
    fs <- info[[id]]$fs; rg <- new$res[[id]]$gci_sevq; rm_ <- new$res[[id]]$mdq
    if (ok(rg) && !is.null(e)) { gs <- attr(rg$value, "gci_sample"); eg <- as.integer(round(e[, 1] * fs) + 1)
      add("gci_se_vq", id, "new", n_c = length(gs), n_ref = length(eg), identical_gci = identical(as.integer(gs), eg))
    } else add("gci_se_vq", id, "new", status = if (is.null(e)) "no golden" else err_of(rg))
    if (ok(rm_) && !is.null(e)) { nfr <- length(rm_$value$mdq)
      ref <- stats::approx(e[, 1], e[, 2], xout = seq(0, by = 0.01, length.out = nfr), rule = 2)$y
      add("mdq", id, "new", n_c = nfr, n_ref = nrow(e), max_abs = max(abs(as.numeric(rm_$value$mdq[, 1]) - ref)))
    } else add("mdq", id, "new", status = if (is.null(e)) "no golden" else err_of(rm_))
  }
}

saveRDS(list(rows = rows, versions = c(old = old$version, new = new$version)), file.path(out, "metrics.rds"))

# ---------- tables ----------
sel <- function(fn) Filter(function(r) identical(r$fn, fn), rows)
tab <- function(fn, cols) {
  rs <- sel(fn); if (!length(rs)) return(character())
  cs <- unique(vapply(rs, function(r) r$case, ""))
  hdr <- c("case", unlist(lapply(cols, function(cn) paste(cn, c("old", "new")))))
  lines <- c(paste0("| ", paste(hdr, collapse = " | "), " |"), paste0("|", paste(rep("---", length(hdr)), collapse = "|"), "|"))
  for (cse in cs) {
    cell <- function(ver, cn) {
      r <- Filter(function(r) r$case == cse && r$ver == ver, rs)
      if (!length(r)) return("-"); r <- r[[1]]
      if (!is.null(r$status)) return(if (cn == cols[1]) paste0("(", r$status, ")") else "")
      x <- r[[cn]]; if (is.logical(x)) as.character(x) else if (is.integer(x) || (is.numeric(x) && is.finite(x) && x == round(x) && abs(x) < 1e6)) as.character(x) else f3(x)
    }
    lines <- c(lines, paste0("| ", paste(c(cse, unlist(lapply(cols, function(cn) c(cell("old", cn), cell("new", cn))))), collapse = " | "), " |"))
  }
  lines
}
md <- character(); H <- function(s) md <<- c(md, "", paste("###", s), "")
H("polarity (agree with MATLAB, +/-1)"); md <- c(md, tab("polarity", c("got", "ref")))
H("SRH (matched frames; voicing disagreement %; gross F0 error >20 % among jointly voiced %)")
md <- c(md, tab("srh", c("n_c", "n_ref", "matched", "vuv_dis_pct", "gross_pct")))
H("GCI (nearest-neighbour timing error vs MATLAB GCIs, ms)"); md <- c(md, tab("gci", c("n_c", "n_ref", "med_ms", "max_ms", "miss_gt1ms")))
H("IAIF glottal flow / derivative (default method = gci; normalised RMS error; _gain = after best scalar gain)")
md <- c(md, tab("iaif", c("n_c", "n_ref", "nrms_g", "nrms_gd", "nrms_g_gain", "gain_g")))
H("IAIF method = 'ola' (new only; old has no equivalent)"); md <- c(md, tab("iaif_ola", c("nrms_g", "nrms_gd")))
H("lst_covarep_vq (relative error of the 5 VQ medians; glottal-flow max; derivative peak; NA counts)")
md <- c(md, tab("vq", c("max_rel_vq", "n_na_vq", "n_na_ref", "rel_gf_max", "rel_gd_peak")))
H("trk_covarep_vq_gci (track error normalised by MATLAB track max, over the five tracks)"); md <- c(md, tab("vq_gci", c("n_c", "n_ref", "max_nerr", "med_nerr")))
H("peakslope (max abs error / max |MATLAB|)"); md <- c(md, tab("peakslope", c("n_c", "n_ref", "max_nerr", "max_abs")))
H("creak (new = segmented default; decision agreement and posterior MAE / max vs MATLAB single call)")
md <- c(md, tab("creak", c("n_c", "n_ref", "bin_agree_pct", "bestlag_pct", "pp_mae", "pp_max")))
H("creak segment = FALSE (new; one call on the whole signal, >= 10000 samples only)"); md <- c(md, tab("creak_noseg", c("bin_agree_pct", "pp_mae", "pp_max")))
H("VAD (mean abs probability error vs MATLAB, per track)"); md <- c(md, tab("vad", c("n_c", "n_ref", "mae_final", "mae_mfcc", "mae_sadjadi", "mae_new")))
H("VAD on a 4 s file: old vs new (new == MATLAB on the short cases; proxy, no long MATLAB VAD golden)"); md <- c(md, tab("vad_long_proxy", c("n_c", "n_ref", "mae_final", "mae_mfcc", "mae_sadjadi", "mae_new")))
H("formant CGDZP (abs Hz error vs MATLAB over matched frames x 5 formants)"); md <- c(md, tab("cgdzp", c("n_c", "n_ref", "med_abs_hz", "p90_abs_hz", "exact_pct")))
H("env_te (MCEP chain; max |R - MATLAB mcep golden|, all nine cases)"); md <- c(md, tab("env_te", c("n_c", "n_ref", "max_abs")))
H("gci_se_vq (GCI sample indices identical to MATLAB se_vq)"); md <- c(md, tab("gci_se_vq", c("n_c", "n_ref", "identical_gci")))
H("mdq (100 Hz track vs approx() of the MATLAB per-GCI MDQ; max abs; a1_win_44k_16 has the known upstream lpcresidual deviation)"); md <- c(md, tab("mdq", c("n_c", "n_ref", "max_abs")))
H("HMPD (vowel_16k)")
for (fn in c("hmpd", "hmpd (seed 1)", "hmpd (MATLAB draws replayed)")) {
  for (r in sel(fn)) md <- c(md, paste0("- ", fn, " ", r$ver, ": ", if (!is.null(r$status)) r$status else
    paste(names(r)[-(1:3)], vapply(r[-(1:3)], function(x) if (is.logical(x)) as.character(x) else f3(x), ""), sep = "=", collapse = ", ")))
}
fld <- do.call(rbind, lapply(sel("vq"), function(r) if (!is.null(r$rel_fields)) data.frame(ver = r$ver, case = r$case, t(r$rel_fields[[1]]), check.names = FALSE)))
if (!is.null(fld)) {
  H("lst_covarep_vq relative error by field across cases (median / max over cases)")
  for (v in c("old", "new")) { d <- fld[fld$ver == v, -(1:2)]
    md <- c(md, paste0("- ", v, ": ", paste(sprintf("%s %s/%s", names(d), vapply(d, function(x) f3(median(x, na.rm = TRUE)), ""),
                                                   vapply(d, function(x) f3(if (all(is.na(x))) NA else max(x, na.rm = TRUE)), "")), collapse = "; "))) }
}
tm <- function(tag) { f <- file.path(out, paste0("timing_", tag, ".rds")); if (file.exists(f)) readRDS(f) }
to <- tm("old"); tn <- tm("new")
if (is.null(to) && !is.null(tn)) {
  H("timing v2 (4 s a1.wav, 44.1 kHz, covarepr 0.3.0, parallel = FALSE; superassp C++ from the installed -O2 copy; median seconds)")
  md <- c(md, "| function | warm-up s | median s | min s | timed runs | timer |", "|---|---|---|---|---|---|",
          sprintf("| %s | %s | %s | %s | %s | %s |", tn$fn, f3(tn$warmup_s), f3(tn$median_s), f3(tn$min_s), tn$iterations, tn$timer))
}
if (!is.null(to) && !is.null(tn)) {
  H("timing (4 s a1.wav, 44.1 kHz, single thread, installed -O2; median seconds; 7 timed runs after 1 warm-up, except trk_hmpd: one timed run for both old and new)")
  m <- merge(to[, c("fn", "median_s")], tn[, c("fn", "median_s", "timer")], by = "fn", suffixes = c("_old", "_new"))
  m <- m[match(to$fn, m$fn), ]
  md <- c(md, "| function | old s | new s | new/old | timer |", "|---|---|---|---|---|",
          sprintf("| %s | %s | %s | %s | %s |", m$fn, f3(m$median_s_old), f3(m$median_s_new), f3(m$median_s_new / m$median_s_old), m$timer))
}
writeLines(md, file.path(out, "tables.md"))
cat(md, sep = "\n")
