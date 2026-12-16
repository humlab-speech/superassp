#!/usr/bin/env Rscript
# Task 0 baseline: run every in-scope (pre-migration) function over the sample
# files with an OLD superassp install (v3.3.1, commit 4f562d52) and store the
# outputs for the Task 12 delta report.
#
# Usage:
#   Rscript tools/covarepr_migration/baseline.R <lib_old> <out_dir> [samples_dir]
# <lib_old>  library holding the old superassp install
# <out_dir>  receives <fn>__<case>.rds plus inventory.rds
# samples    defaults to inst/samples under the old install's package dir
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: baseline.R <lib_old> <out_dir> [samples_dir]")
lib_old <- args[1]; out_dir <- args[2]
.libPaths(c(lib_old, .libPaths()))
suppressMessages(library(superassp, lib.loc = lib_old))
stopifnot(as.character(packageVersion("superassp", lib.loc = lib_old)) == "3.3.1")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

samples <- if (length(args) >= 3) args[3] else system.file("samples", package = "superassp")
files <- list.files(samples, recursive = TRUE, full.names = TRUE,
                    pattern = "\\.(wav|flac|au|aif|aiff|aifc|nist|kay|nsp|mp3|ogg|mp4)$")
stopifnot(length(files) > 0)

# Inventory: rate / bit depth / duration per file (wav headers via av for the rest)
inventory <- do.call(rbind, lapply(files, function(f) {
  info <- tryCatch(av::av_media_info(f), error = function(e) NULL)
  a <- tryCatch(superassp::read_audio(f), error = function(e) NULL)
  data.frame(file = basename(f),
             rate = if (!is.null(a)) attr(a, "sampleRate") else NA_real_,
             duration = if (!is.null(info)) info$duration else NA_real_,
             bits = if (!is.null(a)) {
               b <- attr(a, "sampleFormat"); if (is.null(b)) NA_character_ else as.character(b)
             } else NA_character_,
             codec = if (!is.null(info)) info$audio$codec else NA_character_,
             stringsAsFactors = FALSE)
}))
saveRDS(inventory, file.path(out_dir, "inventory.rds"))

# in-scope functions: fn -> extra args (seed fixed where the algorithm is random)
fns <- list(
  lst_polarity = list(), trk_pitch_srh = list(),
  lst_covarep_gci_sedreams = list(), trk_covarep_iaif = list(),
  lst_covarep_vq = list(), trk_covarep_vq_gci = list(),
  trk_peakslope = list(), trk_covarep_creak = list(),
  trk_covarep_vad_drugman = list(), trk_covarep_env_te = list(),
  trk_formant_cgdzp = list(), trk_hmpd = list(), trk_gfmiaif = list()
)
status <- list()
for (fn in names(fns)) {
  f <- getExportedValue("superassp", fn)
  for (file in files) {
    case <- tools::file_path_sans_ext(basename(file))
    case <- paste0(case, "_", tools::file_ext(file))
    set.seed(1)
    t0 <- proc.time()[["elapsed"]]
    warns <- character()
    res <- withCallingHandlers(
      tryCatch(do.call(f, c(list(file), if ("toFile" %in% names(formals(f))) list(toFile = FALSE), list(verbose = FALSE), fns[[fn]])),
               error = function(e) structure(list(error = conditionMessage(e)), class = "baseline_error")),
      warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
    saveRDS(list(fn = fn, file = basename(file), result = res, warnings = warns,
                 elapsed = proc.time()[["elapsed"]] - t0),
            file.path(out_dir, sprintf("%s__%s.rds", fn, case)))
    status[[length(status) + 1]] <- data.frame(
      fn = fn, case = case, ok = !inherits(res, "baseline_error"),
      msg = if (inherits(res, "baseline_error")) res$error else "")
  }
}
status <- do.call(rbind, status)
saveRDS(status, file.path(out_dir, "status.rds"))
print(table(status$fn, status$ok))
print(inventory)
