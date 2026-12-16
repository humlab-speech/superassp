# covarepr Migration Implementation Plan (rev. 2, 2026-12-16)

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace every COVAREP-derived DSP routine in superassp with calls into `covarepr`, and prove at wrapper level (audio loading, windowing, SSFF/JSTF framing included) that results match MATLAB COVAREP.

**Architecture:** `covarepr` (MATLAB-verified C++, ~100 `cvp_*` exports, GPL >= 3) is the DSP layer. superassp keeps layer 3 only: load audio -> `cvp_*` -> `AsspDataObj` / JSTF. Old R/C++ implementations and bundled model data are deleted (no dual path). Anything covarepr does not export (`trk_gfmiaif`, the VAT family) stays and is listed explicitly.

**Tech Stack:** R, testthat 3e, covarepr (HEAD 3bcde50, 0.1.0), cli, MATLAB R2025b + COVAREP `5a2be5d` (fixture generation only), roxygen2.

**Spec:** `/Users/frkkan96/Documents/src/covarepr/` : `README.md`, `QUIRKS.md`, `vignettes/articles/fidelity-performance.Rmd`, `docs/superpowers/specs/2026-12-05-covarep-cpp-port-design.md`, `docs/superpowers/plans/2026-12-13-parity-expansion.md`, `tests/testthat/helper-bounds*.R`. Baseline superassp commit `4f562d52` (3.3.1).

## What changed since rev. 1

covarepr grew from 8 to ~100 exports: voice quality (`get_vq_params`, `peakslope`, `mdq`, `cpp`, `se_vq`, creak), VAD (`vad_srh/mfcc/drugman`), formants (`formant_cgdzp`, `get_vowel_space`, `maximum_voiced_frequency`), envelopes (`env_*`), sinusoidal + HMPD analysis/synthesis, EGG (`decom`, `oq_egg`, `peakdet`), and whole-signal scripts (`covarep_feature_extraction`, `covarep_feature_formant_extraction_perfile`). So the Appendix gate of rev. 1 is gone: **all `trk_covarep_*`, `trk_peakslope`, `trk_formant_cgdzp`, `trk_hmpd` migrate now.** Only `trk_gfmiaif` has no covarepr counterpart.

## Why (findings, still valid)

In-tree "COVAREP" code is mostly approximation: `lst_polarity` (490 Hz Hamming FIR + own LPC), `lst_covarep_gci_sedreams` (FIR high-pass, `f0mean` silently 100, skewness polarity proxy), `trk_pitch_srh` (forced 16 kHz, `startTime` 0 though first frame centre is 0.05 s), `trk_covarep_iaif` / `lst_covarep_vq` (IAIF on the whole file as one frame), and the `trk_covarep_*` wrappers with self-declared simplifications (true envelope, MFCC, F0 fallback per the covarepr design spec). `assp_load_audio_for_dsp()` also squeezes >16-bit audio to int16. Migration **changes numbers**; NEWS records it.

## Global Constraints

- Faithfulness before speed (CLAUDE.md). Wrappers add no numeric transform except those a task lists.
- Parity bounds = covarepr's `helper-bounds*.R` values copied verbatim (owner-approved 2026-12-05/07/14). Never raise one or add an exception without asking. "PROPOSED" bounds in covarepr QUIRKS (`cpp`, `complex_cepstrum`) are not yet approved: use only after the owner approves them in covarepr.
- Keep function names, `ext`, `tracks`, `outputType`, `nativeFiletypes`, `toFile/explicitExt/outputDirectory`, unless a task says otherwise. No new exports (export-policy test stays green). New covarepr-only features (EGG, `cpp`, `mdq`, `maximum_voiced_frequency`, whole-signal scripts) are **not** wrapped unless the owner asks (YAGNI).
- Errors/warnings via `cli::cli_abort`/`cli_warn`/`R/error_helpers.R`. A per-file failure never aborts a batch.
- Never edit generated files (`RcppExports.*`, `NAMESPACE`, `man/*.Rd`).
- Every use goes through `.require_covarepr(fn)`; every test starts with `skip_if_not_installed("covarepr")`.
- Audio to covarepr: `double`, [-1, 1], source bit depth preserved, channel 1.
- Before each commit: `devtools::document()` + `devtools::test()` green apart from failures listed in memory `project_wrapper_test_failures`.
- Timings only from installed `-O2` builds (memory `feedback_benchmark_optimized_build`).

## Decisions (change before starting if wrong)

| # | Decision | Assumed |
|---|---|---|
| D1 | Dependency type | **Suggests** + guard while covarepr is GitHub-only (CI `extra-packages: github::humlab-speech/covarepr`, as for pladdrr). Move to Imports only after covarepr is on CRAN (it carries `cran-comments` and a CRAN fixture subset, so likely) |
| D2 | Licence | covarepr GPL (>= 3) vs superassp GPL (>= 2). Fine as Suggests. **Moving to Imports requires relicensing superassp to GPL (>= 3)**. Owner OK'd (2026-12-16): stay Suggests now; relicense in the release that moves to Imports |
| D3 | Release | 3.4.0, "Breaking changes" NEWS block |
| D4 | Old code | Deleted, no `legacy` switch; old behaviour measured once (Task 12) |
| D5 | `trk_covarep_iaif` default | `method = "gci"`; Task 0 confirms against COVAREP's own scripts |
| D6 | Event times with `beginTime > 0` | relative to window start (pinned by tests) |
| D7 | Creak on signals >= 10000 samples | covarepr matches MATLAB `filtfilt` bit for bit only below 10000 samples (QUIRKS). **Owner decided: segment.** Wrapper cuts the signal into non-overlapping pieces < 10000 samples, calls `cvp_detect_creaky_voice` per piece, offsets 1-based sample numbers, concatenates. This deliberately deviates from COVAREP on long files (filtfilt edge effects at piece boundaries) and is documented in `@details` + NEWS. Argument `segment = TRUE`; `FALSE` = single call + one warning per file that parity is approximate |
| D8 | HMPD / Rd random draws | wrapper exposes `seed = NULL`; non-NULL calls `set.seed()` around the call (restoring `.Random.seed`) |
| D9 | `trk_gfmiaif` | **Owner decided: add `gfmiaif` to covarepr.** Cross-repo prerequisite (Task G, in `../covarepr`, not executed from this repo). `trk_gfmiaif` stays in-tree until covarepr ships `cvp_gfmiaif`, then migrates (Task 10b) |
| D10 | Fixture reuse | no copy of covarepr's 103 MB set. superassp keeps a small own golden set (< 3 MB) for the wrapper layer; an optional **deep tier** reads covarepr's fixtures when `COVAREPR_FIXTURES` is set |

## Scope

| superassp function | After | Task |
|---|---|---|
| `lst_polarity` | `cvp_polarity_reskew` | 3 |
| `trk_pitch_srh` | `cvp_pitch_srh` | 4 |
| `lst_covarep_gci_sedreams` | polarity + SRH + `cvp_gci_sedreams` pipeline | 5 |
| `trk_covarep_iaif` | `cvp_iaif_gci` / `cvp_iaif_ola` | 6 |
| `lst_covarep_vq`, `trk_covarep_vq_gci` | pipeline + `cvp_get_vq_params` (drops `extract_vq_params_cpp`, `iaif_cpp`) | 7 |
| `trk_peakslope` | `cvp_peakslope` | 8 |
| `trk_covarep_creak` | `cvp_detect_creaky_voice` | 8 |
| `trk_covarep_vad_drugman` | `cvp_vad_drugman` | 9 |
| `trk_covarep_env_te` | `cvp_env_te` (+ the envelope input chain; read COVAREP use) | 9 |
| `trk_formant_cgdzp` | `cvp_formant_cgdzp` | 10 |
| `trk_hmpd` | `cvp_hmpd_analysis` (+ options/features helpers) | 10 |
| `trk_gfmiaif` | `cvp_gfmiaif` once covarepr ships it (D9) | G, 10b |
| VAT family (`trk_*_vat`, `lst_vq_vat`, `src/vat_*.cpp`) | unchanged; different toolkit with its own golden test | - |
| not wrapped: EGG, `cpp`, `mdq`, `maximum_voiced_frequency`, `covarep_feature_*` | follow-up if requested | - |

## Review Focus

1. Untabulated rate (12, 50 kHz): covarepr warns "parity ... not established" (polarity, GCI, SE-VQ, creak). Wrapper surfaces it once per file and still returns a result. Asserted in Tasks 3, 5, 8.
2. No voiced speech / signal < 100 ms / silence: wrapper yields empty result + `cli_warn`, batch continues (covarepr errors: `cvp_gci_sedreams` needs F0, `cvp_iaif_gci` and `cvp_mdq`/`get_vq_params` need >= 2 GCIs). Tasks 5-7.
3. 24/32-bit and stereo input: bit depth preserved, channel 1 used, loader equals an independent `readBin` decode. Task 1.
4. GCIs unsorted or ending in `-1/fs`: dropped/sorted, warning when reordered. Task 5.
5. `beginTime`/`endTime`: sample-accurate, outputs relative to window start, SSFF `startTime` consistent. Tasks 4-10.
6. Frame-time conventions differ per function (SRH `time` = frame centre in s; creak/`cpp` give 1-based sample numbers; `get_vq_params` time is one sample after the instant; `peakslope`/`mdq` give seconds; CGDZP `t_analysis`). Wrapper converts to one SSFF convention (`startTime` + `sampleRate`) and a test per function pins the conversion against the covarepr time column.
7. Long inputs: creak parity degrades at >= 10000 samples (D7); HMPD needs about >= 0.75 s; both are warned/handled, not crashes.

## File Structure

- Create `R/covarepr_helpers.R`: `covarepr_available()`, `.require_covarepr(fn)`, `.cvp_load_wave(file, begin, end, fn)`, `.cvp_call(expr)` (re-signals covarepr warnings via `cli_warn`, once per file/rate), `.cvp_gci_pipeline(x, fs, f0mean, polarity, voiced_only, fn)`, `.cvp_ssff(tracks, fs, start, rate, origFreq)` (shared `AsspDataObj` assembly, replaces the per-wrapper copies), `.cvp_with_seed(seed, expr)`.
- Modify: the wrapper files in the Scope table (`R/list_r_polarity.R`, `ssff_cpp_srh.R`, `list_cpp_covarep_gci.R`, `ssff_cpp_covarep_{iaif,vq,vq_gci,creak,vad_drugman,env_te,formant_cgdzp,hmpd,peakslope}.R`, `ssff_voiceanalysis_peakslope.R` only if it shares code).
- Delete in Task 11 (each after a grep shows no remaining reader): `src/srh_variant.cpp`, `src/iaif.cpp` (keep `get_lpc_residual_cpp`, still used by `trk_formants_tvwlp`), VQ/peakslope/creak/HMPD/CGDZP C++ now superseded, `inst/extdata/{srh_filters,covarep_creak_model,covarep_vad_models}`, `.vad_*`/`.creak_*`/`.hmpd_*` R helpers and their equivalence tests (`test-vad-polarity-helpers-equiv.R`, `test-peakslope-equivalence.R`, `test-hmpd.R` parts).
- Tests: `test-covarepr-loader.R`, `test-covarepr-golden.R`, `test-covarepr-wrappers.R`, `helper-covarepr.R`; fixtures `tests/testthat/golden/covarep/`.
- Tools: `tools/covarepr_migration/{baseline.R,delta_report.R}`.

---

### Task 0: Baseline and spikes

**Files:** Create `tools/covarepr_migration/baseline.R`. Scratch (uncommitted): v3.3.1 install, baseline RDS.
**Interfaces:** Produces `baseline_dir/<fn>__<case>.rds` (old outputs) for Task 12; settles D5, D7, D9.

- [ ] **Step 1:** `git worktree add <scratch>/old 4f562d52`; `R CMD INSTALL --library=<scratch>/lib_old`. Expect version 3.3.1 loads.
- [ ] **Step 2:** `baseline.R` runs every in-scope function over all files in `inst/samples/{sustained,sentences}` (record rate/bit depth/duration), saves results.
- [ ] **Step 3:** From `../covarep` (`COVAREP_feature_extraction.m`, per-file script) record in "Spike results" below: which IAIF variant, defaults, voiced-GCI filtering, which envelope/MFCC chain `env_te` serves, frame grids and `sample_rate` conventions each superassp wrapper must reproduce. Adjust Tasks 5-10.
- [ ] **Step 4:** Confirm covarepr HEAD hash recorded, `packageVersion("covarepr")`, MATLAB runs (`../covarepr/tools/matlab/run.sh fx_selftest`, under a timeout).
- [ ] **Step 5:** Commit `baseline.R`.

**Spike results:** see `tools/covarepr_migration/SPIKE_NOTES.md`. D5 confirmed (`iaif_gci`, p_vt=2*round(fs/2000)+4, p_gl=2*round(fs/4000), d=0.99, hpfilt=1). Voiced-GCI filtering + `unique` required (Task 5). `env_te` serves the MCEP chain on `sin_analysis` frames (Task 9 input chain). `cvp_gfmiaif` absent (Task 10b blocked).

### Task 1: Dependency wiring and wave loader

**Files:** Create `R/covarepr_helpers.R` (helpers above, except those added later), `tests/testthat/helper-covarepr.R`, `tests/testthat/test-covarepr-loader.R`. Modify `DESCRIPTION` (Suggests `covarepr (>= 0.1.0)`), the four workflows under `.github/workflows/` (add `github::humlab-speech/covarepr` beside pladdrr).
**Interfaces:** `covarepr_available(): logical`; `.require_covarepr(fn): invisible(TRUE)`; `.cvp_load_wave(file, begin = 0, end = 0, fn): list(x, fs)` (`x` in [-1,1], channel 1, bit depth preserved, `.warn_if_lossy_input()`, one `cli_warn` per file for >1 channel). `helper-covarepr.R`: `ref_decode_pcm_wav(path)` (base-R `readBin`, PCM 16/24/32), `expect_parity()`, `parity_bounds`, `parity_exceptions`, `expect_bound()`, `expect_gci()` (verbatim from covarepr `helper-bounds.R`, header cites source and approval dates).

- [ ] **Step 1: failing tests:** 16-bit load equals `ref/32768` exactly; 24/32-bit siblings equal `ref/2^23`, `ref/2^31` and are not int16-quantised; stereo -> channel 1 + one warning; `begin=0.5,end=1` length `round(0.5*fs)` +-1 and equals the slice of the full decode; mp3 -> lossy warning; `.require_covarepr("x")` message names `covarepr`.
- [ ] **Step 2:** run `devtools::test(filter = "covarepr-loader")`; expect FAIL.
- [ ] **Step 3:** implement via `read_audio()`, dividing by `2^(bits-1)`; no `.normalize_dsp_audio_int16`. If bit depth is not on the returned object, take it from `av::av_media_info()`.
- [ ] **Step 4:** PASS. **Step 5:** commit `feat: covarepr guard and full-resolution wave loader`.

### Task 2: MATLAB golden fixtures for the wrapper layer

**Files:** Create `tests/testthat/golden/covarep/{generate.m,generate.R,PROVENANCE.md}`, fixtures, `tests/testthat/test-covarepr-golden.R`, `read_golden(case, name)` in `helper-covarepr.R`.
**Interfaces:** per case: raw little-endian float64 `.bin` + `manifest.json` (shape, MATLAB version, COVAREP and covarepr commits, md5s). Outputs per function: `polarity`; `srh_{F0s,VUV,SRHVal,time}`; `gci`; `iaif_{gci,ola}_{g,gd,a,ag}`; `vq_{NAQ,QOQ,H1H2,HRF,PSP}`; `peakslope`; `creak_{pp,bin}`; `vad_{final,mfcc,sadjadi,new,t}`; `env_te` cc/E on a fixed input; `cgdzp_{formants,t}`; `hmpd_{f0s,AE,PDM,PDD}` with recorded MATLAB random draws (covarepr's replay mechanism).

- [ ] **Step 1:** >= 8 cases from superassp's own samples: rates 8, 16, 22.05, 44.1 kHz; 16/24/32-bit; one stereo; one windowed read (`0.5-1.5 s`); one untabulated rate (12 kHz); one unvoiced noise; the 1 s synthetic vowel (non-monotonic GCI quirk). Excerpts <= 2 s (creak stays under 10000 samples is **not** required; it is covered by D7 tests separately: add one short 8 kHz case < 10000 samples for exact creak parity). Total < 3 MB.
- [ ] **Step 2:** `generate.m` adapts `../covarepr/tools/matlab/fx_*.m` and runs the COVAREP pipeline exactly as the wrappers will (per Task 0 spike). Run under a timeout.
- [ ] **Step 3:** `generate.R --check` verifies md5/byte-stability; `PROVENANCE.md` records versions, hashes.
- [ ] **Step 4:** provenance test (every md5 matches; manifest source md5 equals the sample file). PASS.
- [ ] **Step 5:** commit `test: MATLAB COVAREP golden fixtures for covarepr wrappers`.

**Wrapper test recipe (Tasks 3-10).** Each task writes, in this order: (a) wrapper == direct covarepr call on the loader output (exact, `expect_identical` on values); (b) wrapper vs MATLAB golden with the covarepr bound for that output; (c) frame-time/`startTime` convention test (Review Focus 6); (d) windowing test; (e) failure-mode test (empty/silent/short -> warning, batch continues); (f) `toFile = TRUE` round trip via `read_ssff()`; (g) attribute test (`ext`, `tracks`, `outputType`, `nativeFiletypes`). Then: run -> FAIL, implement, run -> PASS, `devtools::document()`, commit. Deep tier: if `COVAREPR_FIXTURES` is set, (b) additionally loops covarepr's committed cases for that function.

### Task 3: `lst_polarity`

**Files:** `R/list_r_polarity.R`, `test-polarity.R`, `test-covarepr-wrappers.R`.
**Interfaces:** `lst_polarity(listOfFiles, beginTime = 0, endTime = 0, use_maxlpresidual = FALSE, toFile = FALSE, return_jstf = FALSE, verbose = TRUE)` -> `data.frame(file, polarity)`, polarity in {1L, -1L}, `NA_integer_` + warning on 0/NaN. Adds `.cvp_call()`.
- [ ] Recipe (a)(b exact)(e)+ 12 kHz warning once + maxlp flag + antisymmetry under inversion. Delete `.polarity_*` helpers and tests. Commit `refactor(polarity): use covarepr RESKEW`.

### Task 4: `trk_pitch_srh`

**Files:** `R/ssff_cpp_srh.R`, new `test-pitch-srh.R`.
**Interfaces:** `trk_pitch_srh(listOfFiles, beginTime = 0, endTime = 0, minF = 50, maxF = 500, windowShift = 10, toFile = FALSE, explicitExt = "srh", outputDirectory = NULL, verbose = TRUE)`. Tracks `f0` (F0s x VUV), `vad`, `srh` (new, SRHVal), REAL64; `sampleRate = 1000/windowShift`; `startTime = beginTime + time[1]`; `origFreq = fs` (no 16 kHz forcing).
- [ ] Recipe + 8 kHz file not resampled + `windowShift = 5` doubles rate. F0/VUV exact, SRHVal within `parity_bounds[["srh"]]`. Commit `refactor(srh): ...`.

### Task 5: `lst_covarep_gci_sedreams`

**Files:** `R/list_cpp_covarep_gci.R`, `R/covarepr_helpers.R`, `test-gci-sedreams.R`.
**Interfaces:** `.cvp_gci_pipeline(x, fs, f0mean = NULL, polarity = NULL, voiced_only = TRUE, fn): list(gci, f0mean, polarity)` (polarity via RESKEW if NULL; `f0mean` = median voiced F0 of `cvp_pitch_srh(50, 500)` if NULL; drop `gci <= 0`; drop unvoiced; sort + `cli_warn` if reordered). `lst_covarep_gci_sedreams(listOfFiles, beginTime = 0, endTime = 0, f0mean = NULL, polarity = NULL, voiced_only = TRUE, return_jstf = FALSE, verbose = TRUE)` -> `data.frame(file, n_gcis, gci_times)`.
- [ ] Recipe with `expect_gci()` exact + exceptions as in covarepr; non-monotonic vowel -> sorted + warning; unvoiced -> `n_gcis == 0` + warning; good+silent batch. Delete `.gci_*`. Commit.

### Task 6: `trk_covarep_iaif`

**Files:** `R/ssff_cpp_covarep_iaif.R`, `test-covarep-iaif.R`.
**Interfaces:** `trk_covarep_iaif(listOfFiles, beginTime = 0, endTime = 0, method = c("gci","ola"), order_vt = NULL, order_gl = NULL, leaky_coef = 0.99, hpfilt = TRUE, toFile = FALSE, explicitExt = "glf", outputDirectory = NULL, verbose = TRUE, ...)`; `hpfilt` TRUE/FALSE -> 1L/0L, integer accepted. Tracks `glottal_flow`, `glottal_derivative` (REAL64, one value per sample). Uses `.cvp_gci_pipeline` for `"gci"`; < 2 GCIs -> skipped + warning.
- [ ] Recipe with `expect_bound(..., "gci_g"|"gci_gd"|"ola_g"|"ola_gd")`; args forwarded; `leaky_coef` outside (0,1) aborts. Commit.

### Task 7: `lst_covarep_vq`, `trk_covarep_vq_gci`

**Files:** `R/ssff_cpp_covarep_vq.R`, `R/ssff_cpp_covarep_vq_gci.R`, `test-covarep-vq.R`, `test-vq-gci.R`.
**Interfaces:** Consumes Tasks 5-6. Replaces `iaif_cpp` + `extract_vq_params_cpp` by `cvp_get_vq_params(gf, gfd, fs, GCI)` (list NAQ, QOQ, H1H2, HRF, PSP; matrices time/value; times one sample after each instant; fs must be whole -> abort with hint otherwise). Output structures unchanged; user-supplied `gci_times` still accepted (validated, sorted, >= 2).
- [ ] Recipe with golden `vq_*` at covarepr default tolerance; HRF on flat-spectrum frames accepts 0 or 24 (QUIRKS, Windows pocketfft); instants with period outside 20-500 Hz give 0 (assert not NA). Commit.

### Task 8: `trk_peakslope`, `trk_covarep_creak`

**Files:** `R/ssff_cpp_covarep_peakslope.R`, `R/ssff_cpp_covarep_creak.R`, their tests (`test-peakslope*.R`, `test-creak.R`).
**Interfaces:** peakslope: `cvp_peakslope(s, fs)` -> (time, slope) at 10 ms, silence -> 0; keep tracks. creak: `cvp_detect_creaky_voice(x, fs)` -> `creak_pp`, `creak_bin` (probability/decision + 1-based sample numbers); track times derived from sample numbers; keep tracks `creak_pp`, `creak_bin`. D7 segmentation when `length(x) >= 10000` (`segment = TRUE`); warning above 22.05 kHz (unstable band-pass); untabulated-rate warning via `.cvp_call`.
- [ ] Recipe; exact creak parity only on the < 10000-sample golden case; long-signal case asserts: each segment's output == direct call on that segment, sample numbers monotone and offset correctly, `segment = FALSE` == direct call + warning; no MATLAB claim for long files (Task 12 reports the delta vs MATLAB on a long file). Commit.

### Task 9: `trk_covarep_vad_drugman`, `trk_covarep_env_te`

**Files:** `R/ssff_cpp_covarep_vad_drugman.R`, `R/ssff_cpp_covarep_env_te.R`, `test-vad-drugman.R`, `test-env-te.R`.
**Interfaces:** vad: `cvp_vad_drugman(wave, fs)` -> `Outs_Final/MFCC/Sadjadi/New`, `t`; wrapper tracks `vad_final, vad_mfcc, vad_sadjadi, vad_new` (REAL64), `sampleRate` from `t` spacing (10 ms), `startTime = t[1]`; internal resample to 16 kHz is covarepr's (no `av` resample). env_te: Task 0 spike decides which signal/spectrum chain feeds `cvp_env_te(S, order, mode, maxit, prec, presmooth_factor, gamma)`; tracks `env_te`, `env_cc` kept.
- [ ] Recipe; vad outputs at default tolerance (nets exact per covarepr); env_te through golden `cc`/`E`. Delete `extdata/covarep_vad_models` only in Task 11. Commit.

### Task 10: `trk_formant_cgdzp`, `trk_hmpd`

**Files:** `R/ssff_cpp_covarep_formant_cgdzp.R`, `R/ssff_cpp_covarep_hmpd.R`, tests. Vowel space is **out of scope** (owner).
**Interfaces:** CGDZP: `cvp_formant_cgdzp(wave, fs, frameSize = 30, frameShift = 10)` -> `formantPeaks` (n x 5, 0 = none), `t_analysis`; wrapper keeps the 0-handling convention of existing tracks (document 0 -> NA mapping only if the old wrapper did). HMPD: `cvp_hmpd_options()` + `cvp_hmpd_analysis(wav, fs, f0s = NULL, opt)` -> `f0s`, `AE`, `PDM`, `PDD`; `seed = NULL` argument (D8); inputs shorter than the minimum -> warning, not crash; MATLAB comparison excludes the first/last 9 voiced HMPDD rows (QUIRKS M5.3).
- [ ] Recipe with seeded replay of the MATLAB draws (covarepr mechanism) for the golden comparison; unseeded run asserts only wrapper == direct call under the same seed. Commit.

### Task G (prerequisite, `../covarepr`): add `cvp_gfmiaif`

Separate repo, separate plan/PR; port COVAREP `gfmiaif.m` with MATLAB parity fixtures and approved bounds per covarepr's own rules. Needs owner approval of any new bound. Blocks Task 10b only; Tasks 0-13 do not wait for it.

### Task 10b: `trk_gfmiaif` (after Task G ships)

**Files:** the existing `trk_gfmiaif` file, its test. Replace in-tree implementation by `cvp_gfmiaif` via `.cvp_call`; recipe (a)-(g); delete old code in the same commit. If covarepr has not shipped by the time Task 13 runs, release 3.4.0 without this task and note `trk_gfmiaif` as the only in-tree COVAREP-derived function.

### Task 11: Delete superseded code, docs, release notes

**Files:** deletions listed in File Structure; `src/Makevars` if it enumerates sources; `CLAUDE.md` (covarepr as dependency, SIMD canonical examples without `srh_variant.cpp`); vignettes (`voice-quality`, `getting_started`); `_pkgdown.yml`; `NEWS.md`; `DESCRIPTION` (3.4.0); `README.md`; `inst/VENDORED_SOURCES.md` if it lists removed items.

- [ ] **Step 1:** for each deletion run `grep -rn <symbol> R src tests inst vignettes`; delete only with zero readers.
- [ ] **Step 2:** `Rcpp::compileAttributes()`; `devtools::clean_dll(); devtools::load_all()` builds.
- [ ] **Step 3:** `devtools::document()`; full `devtools::test()`; new failures block.
- [ ] **Step 4:** NEWS "Breaking changes" with Task 12's measured deltas, new `srh` track, `windowShift`, `method`, `seed`, covarepr install line, bit-depth change.
- [ ] **Step 5:** commit `chore: remove superseded COVAREP-derived code; 3.4.0 notes`.

### Task 12: Migration delta report (characterisation, not a gate)

**Files:** `tools/covarepr_migration/delta_report.R` -> `planning/2026-12-13-covarepr-delta.md`.

- [ ] **Step 1:** per golden case and function: old-vs-MATLAB and new-vs-MATLAB (polarity agreement; F0 gross error >20 % and voicing disagreement; GCI count and median/max timing error in ms; IAIF normalised RMS; VQ relative error; creak decision agreement; VAD probability MAE; formant median abs Hz error vs MATLAB; HMPD feature error). Expect new within bounds, old larger.
- [ ] **Step 2:** timing, installed `-O2` old vs new, `bench::mark`, single thread, 4 s file; report ratios per function (covarepr's own article reports vs MATLAB; do not reuse its numbers).
- [ ] **Step 3:** write report; copy headline numbers into NEWS; re-run `devtools::document()`.
- [ ] **Step 4:** commit.

### Task 13: Whole-package verification

- [ ] `devtools::check()` with covarepr installed: 0 errors, no new warnings/notes.
- [ ] Repeat with covarepr hidden: covarepr tests skip; migrated functions abort with install hint; nothing else breaks.
- [ ] `test-export-policy.R` and golden provenance green. Deep tier run once with `COVAREPR_FIXTURES=../covarepr/tests/fixtures`.
- [ ] `graphify update .`; update memory (migration done, `trk_gfmiaif` open, creak D7 outcome).

## Parallelism

After Tasks 0-2, Tasks 3-4 are independent; 5 needs 3-4; 6 needs 5; 7 needs 5-6; 8, 9, 10 are independent of each other and of 3-7 (they use only Tasks 1-2). Run 8, 9, 10 and the 3-4/5-7 chain as parallel worktrees; merge before Task 11.
