# VAT-port vs covarepr equivalence study (Task B1; gate for B3). NO package code is changed.
#
# Run from the repo root, with covarepr on R_LIBS:
#   R_LIBS=/private/tmp/claude-501/s/080675242331/scratchpad/lib030 \
#     Rscript tools/covarepr_migration/vat_equivalence.R [out_prefix]
# Writes <out_prefix>_vec.csv, <out_prefix>_gci.csv and <out_prefix>.log (default
# tools/covarepr_migration/vat_equivalence_out). Loads superassp with devtools::load_all() once.
#
# Three signal sets:
#   A. MATLAB-VAT golden tests/testthat/golden/voiceanalysis/a1.rds (16 kHz): VAT port and covarepr,
#      each against MATLAB-VAT.
#   B. The 9 MATLAB-COVAREP goldens (tests/testthat/golden/covarep/<case>, native rates): VAT port
#      vs covarepr (and each vs the COVAREP golden, for context).
#   C. Exports (trk_*_vat) run on a1.rds written to a 16 kHz wav, vs the internal .vat_* calls.
suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressMessages(library(covarepr))
args <- commandArgs(TRUE)
prefix <- if (length(args)) args[1] else "tools/covarepr_migration/vat_equivalence_out"
sink(paste0(prefix, ".log"), split = TRUE)
cat("covarepr", as.character(packageVersion("covarepr")), "at", find.package("covarepr"), "\n")
print(unlist(covarepr:::cvp_numerics_info()))
cat("superassp git:", system("git rev-parse --short HEAD", intern = TRUE), "\n")

VEC <- list(); GCI <- list()
q <- function(expr) suppressWarnings(suppressMessages(expr))

`%+%` <- function(a, b) paste0(a, b)
# ---- metrics -----------------------------------------------------------------------------------
# Pair ref[i] with test[i + lag], lag in -maxlag..maxlag chosen to minimise the mean abs difference.
pair_lag <- function(ref, test, maxlag = 0L, mask0 = FALSE) {
  best <- NULL
  for (lag in seq.int(-maxlag, maxlag)) {
    i <- seq_along(ref); j <- i + lag
    ok <- j >= 1 & j <= length(test)
    a <- ref[i[ok]]; b <- test[j[ok]]
    k <- is.finite(a) & is.finite(b)
    if (mask0) k <- k & a != 0 & b != 0
    if (sum(k) < 3) next
    s <- mean(abs(a[k] - b[k]))
    if (is.null(best) || s < best$s) best <- list(s = s, a = a[k], b = b[k], lag = lag)
  }
  best
}
add_vec <- function(set, func, quantity, cmp, ref, test, maxlag = 0L, mask0 = FALSE, extra = "") {
  r <- tryCatch({
    ref <- as.numeric(ref); test <- as.numeric(test)
    p <- pair_lag(ref, test, maxlag, mask0)
    if (is.null(p)) stop("no comparable pairs")
    e <- abs(p$a - p$b)
    data.frame(set = set, func = func, quantity = quantity, cmp = cmp, nref = length(ref), ntest = length(test),
               npair = length(p$a), lag = p$lag, agree = NA_real_, cor = suppressWarnings(stats::cor(p$a, p$b)),
               med_abs = stats::median(e), max_abs = max(e),
               rel_med = stats::median(e) / max(stats::median(abs(p$a)), .Machine$double.eps),
               peak_rel_max = max(e) / max(abs(p$a), .Machine$double.eps), extra = extra,
               stringsAsFactors = FALSE)
  }, error = function(e) data.frame(set = set, func = func, quantity = quantity, cmp = cmp, nref = length(ref),
                                    ntest = length(test), npair = NA, lag = NA, agree = NA_real_, cor = NA, med_abs = NA, max_abs = NA,
                                    rel_med = NA, peak_rel_max = NA, extra = paste("ERR", conditionMessage(e)),
                                    stringsAsFactors = FALSE))
  VEC[[length(VEC) + 1L]] <<- r
  invisible(r)
}
add_flag <- function(set, func, quantity, cmp, ref, test, maxlag = 0L, extra0 = "") {  # 0/1 decisions
  ref <- as.numeric(ref); test <- as.numeric(test)
  best <- NULL
  for (lag in seq.int(-maxlag, maxlag)) {
    i <- seq_along(ref); j <- i + lag; ok <- j >= 1 & j <= length(test)
    a <- ref[i[ok]]; b <- test[j[ok]]
    s <- mean(a != b)
    if (is.null(best) || s < best$s) best <- list(s = s, a = a, b = b, lag = lag)
  }
  VEC[[length(VEC) + 1L]] <<- data.frame(
    set = set, func = func, quantity = quantity, cmp = cmp, nref = length(ref), ntest = length(test),
    npair = length(best$a), lag = best$lag, agree = 1 - best$s, cor = NA, med_abs = NA, max_abs = NA, rel_med = NA, peak_rel_max = NA,
    extra = sprintf("agree=%.1f%% ref_on=%d test_on=%d %s", 100 * (1 - best$s), sum(best$a == 1), sum(best$b == 1), extra0),
    stringsAsFactors = FALSE)
}
# GCI sets, 1-based sample indices. tol1 = 0.5 ms; tol2 = quarter of the median reference period.
add_gci <- function(set, func, cmp, ref, test, fs, extra = "") {
  ref <- sort(as.numeric(ref)); test <- sort(as.numeric(test))
  r <- tryCatch({
    t0 <- stats::median(diff(ref))
    one <- function(tol) {
      d <- vapply(ref, function(r0) { k <- which.min(abs(test - r0)); test[k] - r0 }, 0)  # signed, test - ref
      hit <- abs(d) <= tol
      fa <- sum(vapply(test, function(t0_) min(abs(ref - t0_)) > tol, TRUE))
      list(hit = mean(hit), med_ms = 1000 * stats::median(abs(d[hit])) / fs, bias_smp = stats::median(d[hit]), fa = fa)
    }
    a <- one(0.0005 * fs); b <- one(t0 / 4)
    data.frame(set = set, func = func, cmp = cmp, n_ref = length(ref), n_test = length(test),
               count_ratio = length(test) / length(ref), hit_0.5ms = a$hit, med_err_ms_0.5ms = a$med_ms,
               bias_smp_0.5ms = a$bias_smp, false_0.5ms = a$fa, hit_T0_4 = b$hit, med_err_ms_T0_4 = b$med_ms,
               false_T0_4 = b$fa, T0_4_ms = 1000 * t0 / 4 / fs,
               med_igi_ref_ms = 1000 * t0 / fs, med_igi_test_ms = 1000 * stats::median(diff(test)) / fs,
               extra = extra, stringsAsFactors = FALSE)
  }, error = function(e) data.frame(set = set, func = func, cmp = cmp, n_ref = length(ref), n_test = length(test),
                                    count_ratio = NA, hit_0.5ms = NA, med_err_ms_0.5ms = NA, bias_smp_0.5ms = NA,
                                    false_0.5ms = NA, hit_T0_4 = NA, med_err_ms_T0_4 = NA, false_T0_4 = NA,
                                    T0_4_ms = NA, med_igi_ref_ms = NA, med_igi_test_ms = NA,
                                    extra = paste("ERR", conditionMessage(e)), stringsAsFactors = FALSE))
  GCI[[length(GCI) + 1L]] <<- r
}
mat1 <- function(m) if (is.matrix(m)) m[, 1] else as.numeric(m)   # time-stamped cvp matrices: first column = value? (see val())
val <- function(m, col = "value") { if (is.matrix(m) && !is.null(colnames(m)) && col %in% colnames(m)) m[, col] else mat1(m) }
srh_f0mean <- function(f0s, vuv, lo = 50, hi = 500) {  # COVAREP analysis-script rule (.cvp_gci_pipeline)
  v <- f0s > lo & f0s < hi & vuv == 1
  if (any(v)) stats::median(f0s[v]) else NA_real_
}
# trk_covarep_creak composition (.cvp_creak_segmented): pieces <= 9999 samples (filtfilt exactness)
creak_segmented <- function(x, fs) {
  r <- .cvp_creak_segmented(x, fs, function(xp, fs) covarepr::cvp_detect_creaky_voice(xp, fs))
  list(pp = r$creak_pp[, 1], bin = r$creak_bin[, 1])
}
creak_direct <- function(x, fs) { r <- covarepr::cvp_detect_creaky_voice(x, fs); list(pp = r$creak_pp[, 1], bin = r$creak_bin[, 1]) }

# =================================================================================================
# A. MATLAB-VAT golden, 16 kHz
# =================================================================================================
cat("\n=== A. a1.rds (MATLAB-VAT golden) ===\n")
g <- readRDS("tests/testthat/golden/voiceanalysis/a1.rds"); x <- g$x; fs <- g$fs
S <- "A:a1_16k"
f0g <- g$f0; vg <- g$VUV

## A1 pitch -- golden f0 has 404 rows vs 394 SRH frames: lag found by pair_lag (documented in the report)
pp <- q(.vat_pitch(x, fs, 20, 500, method = "srh")); cat("port pitch frames", length(pp$f0), "\n")
cv20 <- q(cvp_pitch_srh(x, fs, 20, 500, 10)); cv50 <- q(cvp_pitch_srh(x, fs, 50, 500, 10))
for (nm in c("port", "cvp_20_500", "cvp_50_500")) {
  f <- switch(nm, port = pp$f0, cvp_20_500 = cv20$F0s, cvp_50_500 = cv50$F0s)
  v <- switch(nm, port = pp$VUV, cvp_20_500 = cv20$VUVDecisions, cvp_50_500 = cv50$VUVDecisions)
  sv <- switch(nm, port = pp$SRHVal, cvp_20_500 = cv20$SRHVal, cvp_50_500 = cv50$SRHVal)
  add_vec(S, "pitch", "f0 (both voiced)", nm, f0g * (vg == 1), f * (v == 1), maxlag = 12, mask0 = TRUE)
  add_flag(S, "pitch", "VUV", nm, vg, v, maxlag = 12)
  add_vec(S, "pitch", "SRHVal", nm, g$SRHVal, sv, maxlag = 12)
}
add_vec(S, "pitch", "f0 (both voiced) port vs covarepr(20-500)", "port_vs_cvp", cv20$F0s * (cv20$VUVDecisions == 1), pp$f0 * (pp$VUV == 1), maxlag = 12, mask0 = TRUE)
add_flag(S, "pitch", "VUV port vs covarepr(20-500)", "port_vs_cvp", cv20$VUVDecisions, pp$VUV, maxlag = 12)

## A2 creak
cp <- q(.vat_creak_detect(x, fs))
cd <- q(creak_direct(x, fs)); cs <- q(creak_segmented(x, fs))
for (nm in c("port", "cvp_direct", "cvp_segmented")) {
  pst <- switch(nm, port = cp$posterior, cvp_direct = cd$pp, cvp_segmented = cs$pp)
  dec <- switch(nm, port = cp$decision, cvp_direct = cd$bin, cvp_segmented = cs$bin)
  add_vec(S, "creak", "creak_post", nm, g$creak_post, pst, maxlag = 3)
  add_flag(S, "creak", "creak_dec", nm, g$creak_dec, dec, maxlag = 3, extra0 = sprintf("golden_on=%d", sum(g$creak_dec == 1)))
}

## A3 GCI (SE-VQ)
F0m_g <- local({ v <- f0g[vg == 1 & f0g > 20 & f0g < 500]; stats::median(v) })       # VAT rule on golden f0
F0m_c <- srh_f0mean(cv50$F0s, cv50$VUVDecisions)                                      # B2 composition (SRH 50-500)
cat(sprintf("F0mean: golden-VAT rule %.2f, covarepr SRH %.2f\n", F0m_g, F0m_c))
ts <- seq(0, by = 0.010, length.out = length(f0g)); tx <- (seq_along(x) - 1) / fs
f0s <- stats::approx(ts, f0g, tx, rule = 2)$y; vus <- as.integer(stats::approx(ts, vg, tx, method = "constant", rule = 2)$y >= 0.5)
sp0 <- q(.vat_se_vq(x, fs))                                   # what trk_gci_vat runs (own pitch)
sp1 <- q(.vat_se_vq(x, fs, f0s, vus))                         # golden f0/VUV (isolates SE-VQ)
sp2 <- q(.vat_se_vq(x, fs, f0s, vus, var_f0 = TRUE))
sp3 <- q(.vat_se_vq(x, fs, var_f0 = TRUE))
add_gci(S, "gci", "port default (own SRH) vs GCI", g$GCI, sp0$GCI, fs)
add_gci(S, "gci", "port golden f0/VUV vs GCI", g$GCI, sp1$GCI, fs)
add_gci(S, "gci", "port var_f0 golden f0/VUV vs GCI_varF0", g$GCI_varF0, sp2$GCI, fs)
add_gci(S, "gci", "port var_f0 default vs GCI_varF0", g$GCI_varF0, sp3$GCI, fs)
for (fm in c("g", "c")) {
  F0 <- if (fm == "g") F0m_g else F0m_c
  cs1 <- q(cvp_se_vq(x, fs, F0)); gs <- round(as.numeric(cs1) * fs)
  add_gci(S, "gci", sprintf("covarepr se_vq(F0mean=%s) vs GCI", fm), g$GCI, gs, fs, extra = sprintf("F0mean=%.2f", F0))
  add_gci(S, "gci", sprintf("covarepr se_vq(F0mean=%s) +1 sample vs GCI", fm), g$GCI, gs + 1, fs,
          extra = sprintf("identical_after_+1=%s", identical(as.numeric(sort(gs + 1)), as.numeric(sort(g$GCI)))))
  add_gci(S, "gci", sprintf("covarepr se_vq(F0mean=%s) vs GCI_varF0", fm), g$GCI_varF0, gs, fs)
  add_gci(S, "gci", sprintf("covarepr se_vq(F0mean=%s) vs port default", fm), sp0$GCI, gs, fs)
}
# residual / MBS of the VAT port vs golden; covarepr LP residual (se_vq's building block)
add_vec(S, "gci", "res (LP residual)", "port", g$res, sp1$res)
add_vec(S, "gci", "MBS", "port", g$MBS, sp1$MBS)
lp <- q(cvp_lpcresidual(x, round(0.025 * fs), round(0.005 * fs), round(fs / 1000) + 2))
add_vec(S, "gci", "res (LP residual)", "cvp_lpcresidual", g$res, lp$res)
add_vec(S, "gci", "res (LP residual, peak-normalised)", "cvp_lpcresidual", g$res / max(abs(g$res)), lp$res / max(abs(lp$res)))

## A4 IAIF, golden GCI. Golden g_iaif = glottal-flow DERIVATIVE (existing tests feed it to the VQ code).
ip <- q(.vat_iaif(x, fs, GCI = g$GCI)); pvt <- round(fs / 1000) + 2
ic_d <- q(cvp_iaif_gci(x, fs, g$GCI / fs))                       # covarepr default orders (20, 4)
ic_m <- q(cvp_iaif_gci(x, fs, g$GCI / fs, p_vt = pvt, p_gl = 4)) # VAT orders (18, 4)
# covarepr time convention: t = (sample - 1) / fs (zero-based; cvp_se_vq returns (idx-1)/fs, cvp_mdq matched to 0 error
# with (GCI - 1)/fs). So 1-based GCI samples go in as (GCI - 1)/fs.
ic_d1 <- q(cvp_iaif_gci(x, fs, (g$GCI - 1) / fs))
ic_m1 <- q(cvp_iaif_gci(x, fs, (g$GCI - 1) / fs, p_vt = pvt, p_gl = 4))
for (z in list(list("port dg", ip$dg), list("cvp default orders gd (GCI/fs)", ic_d$gd), list("cvp VAT orders gd (GCI/fs)", ic_m$gd),
               list("cvp default orders gd ((GCI-1)/fs)", ic_d1$gd), list("cvp VAT orders gd ((GCI-1)/fs)", ic_m1$gd))) {
  add_vec(S, "iaif", "g_iaif (derivative)", z[[1]], g$g_iaif, z[[2]])
  add_vec(S, "iaif", "g_iaif (derivative, peak-normalised)", z[[1]], g$g_iaif / max(abs(g$g_iaif)), z[[2]] / max(abs(z[[2]])))
}
add_vec(S, "iaif", "flow g vs golden-derivative integral", "port g vs cumsum(g_iaif)", cumsum(g$g_iaif), ip$g)

## A5 voice quality on golden GCI
vp_gold <- q(.vat_voice_quality(g$g_iaif, fs, g$GCI))   # port VQ on the golden derivative (isolates VQ code)
vp_e2e <- q(.vat_voice_quality(ip$dg, fs, g$GCI))       # port IAIF -> VQ
vq_c <- function(ic) q(cvp_get_vq_params(ic$g, ic$gd, fs, g$GCI / fs))
vc_d <- vq_c(ic_d); vc_m <- vq_c(ic_m)
vq_c1 <- function(ic) q(cvp_get_vq_params(ic$g, ic$gd, fs, (g$GCI - 1) / fs))
vc_d1 <- vq_c1(ic_d1); vc_m1 <- vq_c1(ic_m1)
gold_vq <- list(NAQ = g$NAQ, QOQ = g$QOQ, H1H2 = g$H1H2_param, HRF = g$HRF)
for (k in names(gold_vq)) {
  add_vec(S, "vq", k, "port (golden g_iaif)", gold_vq[[k]], vp_gold[[k]], mask0 = TRUE)
  add_vec(S, "vq", k, "port (end-to-end)", gold_vq[[k]], vp_e2e[[k]], mask0 = TRUE)
  add_vec(S, "vq", k, "cvp (default IAIF orders)", gold_vq[[k]], val(vc_d[[k]]), mask0 = TRUE)
  add_vec(S, "vq", k, "cvp (VAT IAIF orders)", gold_vq[[k]], val(vc_m[[k]]), mask0 = TRUE)
  add_vec(S, "vq", k, "cvp (default IAIF orders, (GCI-1)/fs)", gold_vq[[k]], val(vc_d1[[k]]), mask0 = TRUE)
  add_vec(S, "vq", k, "cvp (VAT IAIF orders, (GCI-1)/fs)", gold_vq[[k]], val(vc_m1[[k]]), mask0 = TRUE)
}
# VQ code in isolation: identical IAIF output (the port's g, dg) into both VQ implementations
vc_port_in <- q(cvp_get_vq_params(ip$g, ip$dg, fs, (g$GCI - 1) / fs))
for (k in names(gold_vq)) add_vec(S, "vq", k, "cvp VQ on port IAIF", gold_vq[[k]], val(vc_port_in[[k]]), mask0 = TRUE)
for (k in names(gold_vq)) add_vec(S, "vq", k, "cvp VQ vs port VQ (same IAIF)", vp_e2e[[k]], val(vc_port_in[[k]]), mask0 = TRUE)
cat("HRF summary golden/port/cvp (golden HRF is degenerate if constant):\n"); print(rbind(golden = summary(g$HRF), port = summary(vp_gold$HRF), cvp = summary(val(vc_m1$HRF))))
cat("golden HRF unique values:", length(unique(g$HRF)), "\n")
cat("covarepr PSP rows:", nrow(vc_m$PSP), "(no PSP in VAT golden or port)\n")
cat("golden zero-count NAQ/QOQ/H1H2/HRF:", sapply(gold_vq, function(v) sum(v == 0)), "\n")

## A6 peakslope
psp <- q(.vat_peak_slope(x, fs)); psc <- q(cvp_peakslope(x, fs))
add_vec(S, "peakslope", "ps", "port", g$ps, psp, maxlag = 2)
add_vec(S, "peakslope", "ps", "covarepr", g$ps, psc[, "slope"], maxlag = 2)
add_vec(S, "peakslope", "ps port vs covarepr", "port_vs_cvp", psc[, "slope"], psp, maxlag = 2)

## A7 MDQ: golden residual + golden GCI
md_p <- q(.vat_mdq(g$res, fs, g$GCI)); md_c <- q(cvp_mdq(g$res, fs, g$GCI / fs))
add_vec(S, "mdq", "mdq (golden res+GCI)", "port", g$mdq, md_p, mask0 = TRUE)
add_vec(S, "mdq", "mdq (golden res+GCI)", "covarepr", g$mdq, val(md_c, "mdq"), mask0 = TRUE)
for (sh in c(-1, 1)) add_vec(S, "mdq", sprintf("mdq (golden res, GCI%+d sample)", sh), "covarepr", g$mdq, val(q(cvp_mdq(g$res, fs, (g$GCI + sh) / fs)), "mdq"), mask0 = TRUE)
# Full B2 composition, nothing taken from the golden except the signal: se_vq GCIs (+1 sample) and cvp_lpcresidual
gs1 <- round(as.numeric(q(cvp_se_vq(x, fs, F0m_c))) * fs) + 1
add_vec(S, "mdq", "mdq (composed: cvp_se_vq + cvp_lpcresidual + cvp_mdq)", "covarepr", g$mdq, val(q(cvp_mdq(lp$res, fs, (gs1 - 1) / fs)), "mdq"), mask0 = TRUE,
        extra = sprintf("identical GCI set=%s", identical(as.numeric(gs1), as.numeric(g$GCI))))
# B2 composition: covarepr LP residual -> cvp_mdq (golden GCI)
add_vec(S, "mdq", "mdq (cvp_lpcresidual res)", "covarepr", g$mdq, val(q(cvp_mdq(lp$res, fs, g$GCI / fs)), "mdq"), mask0 = TRUE)
add_vec(S, "mdq", "mdq (port res)", "port", g$mdq, q(.vat_mdq(sp1$res, fs, g$GCI)), mask0 = TRUE)

# =================================================================================================
# C. Exports on a1.rds written as 16 kHz wav, vs the internal calls above
# =================================================================================================
cat("\n=== C. exports ===\n")
write_wav32 <- function(path, x, fs) {
  v <- as.integer(pmin(pmax(round(x * 2^31), -2^31), 2^31 - 1)); n <- length(v)
  con <- file(path, "wb"); on.exit(close(con))
  writeBin(charToRaw("RIFF"), con); writeBin(as.integer(36L + 4L * n), con, size = 4L)
  writeBin(charToRaw("WAVEfmt "), con); writeBin(16L, con, size = 4L)
  writeBin(c(1L, 1L), con, size = 2L); writeBin(c(as.integer(fs), as.integer(fs * 4L)), con, size = 4L)
  writeBin(c(4L, 32L), con, size = 2L); writeBin(charToRaw("data"), con); writeBin(as.integer(4L * n), con, size = 4L)
  writeBin(v, con, size = 4L)
}
wav <- tempfile(fileext = ".wav"); write_wav32(wav, x / max(abs(x)), fs)   # exports peak-normalise anyway
SC <- "C:exports_vs_internal"
ex <- function(f, ...) tryCatch(q(f(wav, toFile = FALSE, verbose = FALSE, ...)), error = function(e) { cat("EXPORT ERR", conditionMessage(e), "\n"); NULL })
e1 <- ex(trk_pitch_vat); if (!is.null(e1)) { add_vec(SC, "trk_pitch_vat", "f0 (voiced; export zeroes unvoiced)", "export vs port", pp$f0 * (pp$VUV == 1), e1$f0, maxlag = 2); add_vec(SC, "trk_pitch_vat", "srh_val", "export vs port", pp$SRHVal, e1$srh_val, maxlag = 2) }
e2 <- ex(trk_creak_vat); if (!is.null(e2)) add_vec(SC, "trk_creak_vat", "creak_pp", "export vs port", cp$posterior, e2$creak_pp, maxlag = 2)
e3 <- ex(trk_gci_vat); if (!is.null(e3)) add_gci(SC, "trk_gci_vat", "export vs port default", sp0$GCI, e3$gci_sample[, 1], fs)
e4 <- ex(trk_iaif_vat); if (!is.null(e4)) add_vec(SC, "trk_iaif_vat", "glottal_derivative (peak-norm)", "export vs port(own GCI)",
                                                 q(.vat_iaif(x, fs, GCI = sp0$GCI))$dg / max(abs(q(.vat_iaif(x, fs, GCI = sp0$GCI))$dg)),
                                                 e4$glottal_derivative / max(abs(e4$glottal_derivative)))
e5 <- ex(lst_vq_vat); if (!is.null(e5)) { cat("lst_vq_vat n_gci", length(e5$gci_time), "\n"); add_gci(SC, "lst_vq_vat", "gci_time vs port default", sp0$GCI, round(e5$gci_time * fs + 1), fs) }
e6 <- ex(trk_peakslope_vat); if (!is.null(e6)) add_vec(SC, "trk_peakslope_vat", "peak_slope", "export vs port", psp, e6$peak_slope, maxlag = 2)
e7 <- ex(trk_mdq_vat); if (!is.null(e7)) cat("trk_mdq_vat frames", length(e7$mdq), " (per-GCI mdq interpolated onto a 10 ms grid; golden mdq is per GCI)\n")

# =================================================================================================
# B. COVAREP goldens at native rates
# =================================================================================================
cat("\n=== B. COVAREP goldens ===\n")
gdir <- "tests/testthat/golden/covarep"
rd <- function(case, name) {
  m <- jsonlite::read_json(file.path(gdir, case, "manifest.json")); a <- m$arrays[[name]]
  if (is.null(a)) return(NULL)
  shape <- as.integer(unlist(a$shape))
  v <- if (grepl("\\.rds$", a$file)) as.numeric(readRDS(file.path(gdir, case, a$file))) else readBin(file.path(gdir, case, a$file), "double", n = prod(shape), size = 8L, endian = "little")
  if (length(shape) == 2L && min(shape) > 1L) dim(v) <- shape
  v
}
# Time-stamped goldens (vq_*, peakslope) are stored as a flat [2n, 1] column-major vector: n times, then n values.
rdc <- function(case, name, col = 2L) { v <- rd(case, name); if (is.matrix(v)) v[, col] else v[(length(v) / 2 + 1):length(v)] }
cases <- jsonlite::read_json(file.path(gdir, "cases.json"))
for (cs_ in cases) {
  id <- cs_$id; S <- paste0("B:", id)
  m <- jsonlite::read_json(file.path(gdir, id, "manifest.json"))
  src <- if (isTRUE(m$source$synth)) file.path(gdir, "cases", basename(m$source$file)) else m$source$file
  if (!file.exists(src)) src <- system.file(sub("^inst/", "", m$source$file), package = "superassp")
  w <- tryCatch(q(.cvp_load_wave(src, m$source$begin, m$source$end, fn = "b1")), error = function(e) NULL)
  if (is.null(w)) { cat(id, "LOAD FAILED\n"); next }
  fsb <- w$fs; pol <- rd(id, "polarity"); if (is.null(pol) || !is.finite(pol)) pol <- 1
  xb <- pol * w$x; cat(sprintf("--- %s fs=%g n=%d pol=%g\n", id, fsb, length(xb), pol))
  step <- function(label, expr) tryCatch(expr, error = function(e) { cat("  [", label, "] ERR:", conditionMessage(e), "\n"); NULL })

  # pitch
  cp_ <- step("cvp srh", q(cvp_pitch_srh(xb, fsb, 50, 500, 10))); pt_ <- step("port srh", q(.vat_pitch(xb, fsb, 50, 500, "srh")))
  gF <- rd(id, "srh_F0s"); gV <- rd(id, "srh_VUV"); gS <- rd(id, "srh_SRHVal")
  if (!is.null(cp_) && !is.null(gF)) { add_vec(S, "pitch", "f0", "cvp vs golden", gF * (gV == 1), cp_$F0s * (cp_$VUVDecisions == 1), mask0 = TRUE); add_flag(S, "pitch", "VUV", "cvp vs golden", gV, cp_$VUVDecisions); add_vec(S, "pitch", "SRHVal", "cvp vs golden", gS, cp_$SRHVal) }
  if (!is.null(pt_) && !is.null(gF)) { add_vec(S, "pitch", "f0", "port vs golden", gF * (gV == 1), pt_$f0 * (pt_$VUV == 1), maxlag = 12, mask0 = TRUE); add_flag(S, "pitch", "VUV", "port vs golden", gV, pt_$VUV, maxlag = 12); add_vec(S, "pitch", "SRHVal", "port vs golden", gS, pt_$SRHVal, maxlag = 12) }
  if (!is.null(pt_) && !is.null(cp_)) { add_vec(S, "pitch", "f0", "port vs cvp", cp_$F0s * (cp_$VUVDecisions == 1), pt_$f0 * (pt_$VUV == 1), maxlag = 12, mask0 = TRUE); add_flag(S, "pitch", "VUV", "port vs cvp", cp_$VUVDecisions, pt_$VUV, maxlag = 12); add_vec(S, "pitch", "SRHVal", "port vs cvp", cp_$SRHVal, pt_$SRHVal, maxlag = 12) }

  # creak
  cc_ <- step("cvp creak", q(if (length(xb) < 10000) creak_direct(xb, fsb) else creak_segmented(xb, fsb)))
  pc_ <- step("port creak", q(.vat_creak_detect(xb, fsb)))
  gP <- rd(id, "creak_pp"); gB <- rd(id, "creak_bin"); if (is.matrix(gP)) gP <- gP[, 1]; if (is.matrix(gB)) gB <- gB[, 1]
  if (!is.null(cc_) && !is.null(gP)) { add_vec(S, "creak", "creak_pp", "cvp vs golden", gP, cc_$pp); add_flag(S, "creak", "creak_bin", "cvp vs golden", gB, cc_$bin) }
  if (!is.null(pc_) && !is.null(gP)) { add_vec(S, "creak", "creak_pp", "port vs golden", gP, pc_$posterior, maxlag = 3); add_flag(S, "creak", "creak_bin", "port vs golden", gB, pc_$decision, maxlag = 3) }
  if (!is.null(pc_) && !is.null(cc_)) { add_vec(S, "creak", "creak_pp", "port vs cvp", cc_$pp, pc_$posterior, maxlag = 3); add_flag(S, "creak", "creak_bin", "port vs cvp", cc_$bin, pc_$decision, maxlag = 3) }

  # GCI: covarepr se_vq (B2 composition: SRH 50-500 -> F0mean) vs port SE-VQ (own pitch); golden gci = gci_sedreams
  F0m <- if (!is.null(cp_)) srh_f0mean(cp_$F0s, cp_$VUVDecisions) else NA
  gG <- rd(id, "gci")
  cg_ <- if (is.finite(F0m)) step("cvp se_vq", round(as.numeric(q(cvp_se_vq(xb, fsb, F0m))) * fsb)) else NULL
  pg_ <- step("port se_vq", q(.vat_se_vq(xb, fsb))$GCI)
  if (!is.null(cg_) && !is.null(pg_)) add_gci(S, "gci", "port se_vq vs cvp se_vq", cg_, pg_, fsb)
  if (!is.null(gG) && !is.null(cg_)) add_gci(S, "gci", "cvp se_vq vs golden gci_sedreams", gG, cg_, fsb, "different algorithms by design")
  if (!is.null(gG) && !is.null(pg_)) add_gci(S, "gci", "port se_vq vs golden gci_sedreams", gG, pg_, fsb, "different algorithms by design")

  # IAIF on the golden GCI (golden pipeline's own p_vt/p_gl for covarepr; port: vt order = golden p_vt, gl order fixed 4)
  gI <- rd(id, "iaif_gci_gd"); pvt_ <- m$params$p_vt; pgl_ <- m$params$p_gl
  if (!is.null(gG) && length(gG) >= 2 && !is.null(gI)) {
    ic_ <- step("cvp iaif", q(cvp_iaif_gci(xb, fsb, gG / fsb, p_vt = pvt_, p_gl = pgl_)))   # as the COVAREP golden script
    ip_ <- step("port iaif", q(.vat_iaif(xb, fsb, GCI = as.integer(gG), p = pvt_)))
    nrm <- function(v) v / max(abs(v))
    if (!is.null(ic_)) add_vec(S, "iaif", "gd (peak-norm)", "cvp vs golden", nrm(gI), nrm(ic_$gd))
    if (!is.null(ip_)) add_vec(S, "iaif", "gd (peak-norm)", "port vs golden", nrm(gI), nrm(ip_$dg))
    if (!is.null(ic_) && !is.null(ip_)) add_vec(S, "iaif", "gd (peak-norm)", "port vs cvp", nrm(ic_$gd), nrm(ip_$dg))
    # VQ
    if (!is.null(ic_)) {
      vc_ <- step("cvp vq", q(cvp_get_vq_params(ic_$g, ic_$gd, fsb, gG / fsb)))
      vp_ <- if (!is.null(ip_)) step("port vq", q(.vat_voice_quality(ip_$dg, fsb, as.integer(gG)))) else NULL
      for (k in c("NAQ", "QOQ", "H1H2", "HRF")) {
        gq <- rdc(id, paste0("vq_", k)); if (is.null(gq)) next
        if (!is.null(vc_)) add_vec(S, "vq", k, "cvp vs golden", gq, val(vc_[[k]]), mask0 = TRUE)
        if (!is.null(vp_)) add_vec(S, "vq", k, "port vs golden", gq, vp_[[k]], mask0 = TRUE)
        if (!is.null(vc_) && !is.null(vp_)) add_vec(S, "vq", k, "port vs cvp", val(vc_[[k]]), vp_[[k]], mask0 = TRUE)
      }
    }
    # MDQ (no golden): same covarepr LP residual and golden GCI into both implementations
    lpb <- step("cvp lpres", q(cvp_lpcresidual(xb, round(0.025 * fsb), round(0.005 * fsb), round(fsb / 1000) + 2)))
    if (!is.null(lpb)) {
      # cvp times are zero-based: (GCI - 1)/fs (exact in A)
      mc_ <- step("cvp mdq", q(cvp_mdq(lpb$res, fsb, (gG - 1) / fsb))); mp_ <- step("port mdq", q(.vat_mdq(lpb$res, fsb, as.integer(gG))))
      if (!is.null(mc_) && !is.null(mp_)) add_vec(S, "mdq", "mdq", "port vs cvp", val(mc_, "mdq"), mp_, mask0 = TRUE)
    }
  }
  # peakslope
  gPS <- rdc(id, "peakslope"); psc_ <- step("cvp ps", q(cvp_peakslope(xb, fsb))); psp_ <- step("port ps", q(.vat_peak_slope(xb, fsb)))
  if (!is.null(psc_) && !is.null(gPS)) add_vec(S, "peakslope", "ps", "cvp vs golden", gPS, psc_[, "slope"])
  if (!is.null(psp_) && !is.null(gPS)) add_vec(S, "peakslope", "ps", "port vs golden", gPS, psp_, maxlag = 2)
  if (!is.null(psp_) && !is.null(psc_)) add_vec(S, "peakslope", "ps", "port vs cvp", psc_[, "slope"], psp_, maxlag = 2)
}

# ---- write -------------------------------------------------------------------------------------
vec <- do.call(rbind, VEC); gc <- do.call(rbind, GCI)
utils::write.csv(vec, paste0(prefix, "_vec.csv"), row.names = FALSE)
utils::write.csv(gc, paste0(prefix, "_gci.csv"), row.names = FALSE)
options(width = 250, digits = 4)
cat("\n=== A: vector metrics ===\n"); print(vec[startsWith(vec$set, "A:") | startsWith(vec$set, "C:"), -1], row.names = FALSE)
cat("\n=== A/C: GCI metrics ===\n"); print(gc[startsWith(gc$set, "A:") | startsWith(gc$set, "C:"), -1], row.names = FALSE)
cat("\n=== B: GCI metrics ===\n"); print(gc[startsWith(gc$set, "B:"), ], row.names = FALSE)
b <- vec[startsWith(vec$set, "B:"), ]
cat("\n=== B: vector metrics (all cases) ===\n"); print(b, row.names = FALSE)
# ---- aggregate over the 9 COVAREP goldens ------------------------------------------------------
if (nrow(b)) {
  key <- paste(b$func, b$quantity, b$cmp, sep = " | ")
  ag <- do.call(rbind, lapply(split(b, key), function(d) data.frame(
    key = d$func[1] %+% " | " %+% d$quantity[1] %+% " | " %+% d$cmp[1], ncases = nrow(d),
    min_cor = suppressWarnings(min(d$cor, na.rm = TRUE)), med_cor = suppressWarnings(stats::median(d$cor, na.rm = TRUE)),
    max_med_abs = suppressWarnings(max(d$med_abs, na.rm = TRUE)), max_rel_med = suppressWarnings(max(d$rel_med, na.rm = TRUE)),
    max_peak_rel = suppressWarnings(max(d$peak_rel_max, na.rm = TRUE)), min_agree = suppressWarnings(min(d$agree, na.rm = TRUE)), stringsAsFactors = FALSE)))
  cat("\n=== B aggregate (over cases) ===\n"); print(ag, row.names = FALSE)
  utils::write.csv(ag, paste0(prefix, "_Bagg.csv"), row.names = FALSE)
  bg <- gc[startsWith(gc$set, "B:"), ]
  agg_g <- do.call(rbind, lapply(split(bg, paste(bg$func, bg$cmp)), function(d) data.frame(
    cmp = d$cmp[1], ncases = nrow(d), count_ratio_range = sprintf("%.2f-%.2f", min(d$count_ratio, na.rm = TRUE), max(d$count_ratio, na.rm = TRUE)),
    hit_0.5ms_median = stats::median(d$hit_0.5ms, na.rm = TRUE), hit_T0_4_median = stats::median(d$hit_T0_4, na.rm = TRUE),
    hit_T0_4_min = min(d$hit_T0_4, na.rm = TRUE), stringsAsFactors = FALSE)))
  cat("\n=== B GCI aggregate ===\n"); print(agg_g, row.names = FALSE)
}
sink()
