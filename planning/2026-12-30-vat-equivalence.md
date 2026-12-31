# VAT port vs covarepr equivalence study (Task B1)

**Summary:** pitch KEEP, creak KEEP, gci DELETE-after-B2, iaif KEEP, vq KEEP, peakslope DELETE, mdq DELETE-after-B2.

Gate for B3 (deleting VAT code). Nothing is removed in this task.

- Script: `tools/covarepr_migration/vat_equivalence.R` (re-runnable; loads superassp once with `devtools::load_all()`).
- Raw numbers: `tools/covarepr_migration/vat_equivalence_out_{vec,gci,Bagg}.csv` and `vat_equivalence_out.log` (covarepr 0.3.0). `vat_equivalence_out_lib021_vec.csv` is the same run on covarepr 0.2.1.
- superassp `7c0bf00e` (branch covarepr-leverage). covarepr build used: 0.3.0 at `d7f3888` (installed in scratch lib `lib030`, -O2; build identity as stated in the brief; the read-only covarepr checkout is now at `e5c3a615`, not used). `cvp_numerics_info()`: `fft = fftw-3.3.8`, `libm = fdlibm-5.3` (macOS arm64). Cross-check lib021 (0.2.1, `pocketfft`): all 363 vector rows and 38 GCI rows agree with 0.3.0 to better than 1e-6, so no verdict depends on the FFT backend.
- Signals: (A) `tests/testthat/golden/voiceanalysis/a1.rds`, MATLAB Voice Analysis Toolkit (Kane), 16 kHz, 64566 samples. (B) the 9 MATLAB-COVAREP goldens at their native rates (8, 12, 16, 22.05, 44.1 kHz; one stereo, three windowed, one noise, one creaky). (C) the `trk_*_vat` / `lst_vq_vat` exports run on a1.rds written as a 16 kHz wav.
- "port" = the `.vat_*` internals that the exports call, run on the exact golden signal. Exports peak-normalise the audio and read it through `av`; run on a1.rds they equal the internals to 1e-8 or better (section C), so the table uses the internals.

## Verdicts

| VAT export | covarepr route | Verdict | Reason |
|---|---|---|---|
| `trk_pitch_vat` | `cvp_pitch_srh` | KEEP (near miss) | covarepr closer on f0 and SRHVal, but VUV agrees on 98.5% of frames vs 100% for the port (6 of 404 frames); no quirk explains it. |
| `trk_creak_vat` | `cvp_detect_creaky_voice` | KEEP | The replacement that exists (`trk_covarep_creak`, segmented to 9999 samples) is worse than the port on the only golden quantity (creak_post cor 0.17 vs 0.55; 40 false creaky frames, 9.9%, where golden has 0). The `filtfilt` quirk explains the gap but does not make a worse replacement acceptable. `creak_dec` is all zero in the golden, so decisions are unvalidated. Would flip to DELETE if the segmentation/`filtfilt` limit is fixed upstream, or the owner accepts the degradation. |
| `trk_gci_vat` | `cvp_se_vq` (+ `cvp_lpcresidual`) | DELETE-after-B2 (needs `trk_covarep_gci_se_vq`) | covarepr reproduces MATLAB-VAT GCI exactly (430/430 after a 1-sample index shift); the port has 467 GCIs, 89% hit. Loses `var_f0`, `use_creak`, the `residual` track (recoverable via `cvp_lpcresidual`), MBS and `F0max`. Covarepr fixed-F0 is closer to `GCI_varF0` than the port's var-F0 (95.1% vs 78.6% hit within 0.5 ms). The exactness rests on one file and one F0mean (121 Hz). |
| `trk_iaif_vat` | `cvp_iaif_gci` | KEEP | Port cor 0.994 to MATLAB-VAT g_iaif, covarepr 0.83-0.86; different algorithm (COVAREP windowed overlap-add vs VAT GCI-synchronous LPC), not a covarepr quirk. |
| `lst_vq_vat` | `cvp_get_vq_params` after `cvp_iaif_gci` | KEEP | End-to-end NAQ/QOQ/H1H2 are further from MATLAB-VAT (cor 0.90/0.84/0.91 vs 0.996/0.971/0.991); the gap is the IAIF, not the VQ formulas. |
| `trk_peakslope_vat` | `cvp_peakslope` (existing `trk_peakslope`) | DELETE | covarepr 1.7e-16 vs 2.2e-11 for the port (largest per-case median error against the 9 COVAREP goldens, section B); both cor 1.0. See parity note below. |
| `trk_mdq_vat` | `cvp_mdq` (+ composition below) | DELETE-after-B2 (needs `trk_covarep_mdq`) | covarepr is exact (0 error) on MATLAB-VAT mdq with zero-based GCI times; composed from the signal alone also 0 error. |

Evidence limits: the MATLAB-VAT evidence is a single file (a1), a single rate (16 kHz); `creak_dec` is all zero, HRF is identically 1 and there is no PSP in the golden. Deleting a VAT function drops VAT behaviour that was never validated beyond these.

Rule used (applied strictly: a documented quirk explains a gap but does not make a worse replacement acceptable): covarepr at least as close to MATLAB-VAT as the port on every quantity (GCI by count and timing), or the gap is explained by a documented covarepr quirk.

## Time convention (needed by B2)

covarepr times are zero-based: `t = (sample - 1) / fs`.

- `cvp_se_vq` returns `(idx - 1)/fs`: `round(t * fs) + 1` equals the MATLAB-VAT 1-based sample index (identical set, 430/430). `round(t * fs)` alone is 1 sample early.
- `cvp_mdq(res, fs, GCI/fs)` with the golden 1-based GCI: cor 0.899, median error 3.0e-3. With `(GCI - 1)/fs`: error exactly 0. With `(GCI + 1)/fs`: cor 0.818. So pass `(GCI - 1)/fs` for 1-based sample indices.
- `cvp_iaif_gci` and `cvp_get_vq_params` are insensitive to the shift (IAIF cor 0.8293 vs 0.8288; table rows below give both).
- Do not reuse `.cvp_gci_pipeline()` for a VAT replacement: it calls `cvp_gci_sedreams` (a different GCI algorithm; `round(t*fs)` is its convention) and applies a polarity decision and VUV filter that MATLAB-VAT SE_VQ does not.

## A. MATLAB-VAT golden (a1.rds, 16 kHz): port vs covarepr, each against MATLAB-VAT

Metrics: cor, median and max absolute error over frames/samples that are defined on both sides (for zero-means-undefined quantities, frames where either side is 0 are excluded; see counts). GCI: tolerance 0.5 ms (8 samples) for hit and timing, and a quarter of the median period (2.08 ms) as a second tolerance; a test GCI is false if no reference GCI lies within the tolerance.

### Pitch (`trk_pitch_vat` / `cvp_pitch_srh`)

The golden `f0` has 404 rows (5 padding frames at each end); covarepr gives 394 frames starting at 0.05 s; frame k of covarepr = golden row k + 5 (lag found by minimising the error, recorded in the CSV). The port has 404 rows and aligns at lag 0. `trk_pitch_vat` returns f0 = 0 where VUV = 0; golden f0 holds the raw SRH value in unvoiced frames, so f0 is compared only where both sides are voiced.

| quantity | port | covarepr (20-500 = 50-500 Hz) |
|---|---|---|
| f0, 267 voiced frames | cor 0.970, median 0, max 1 Hz (port f0 is whole Hz, 1 Hz below golden in many frames) | cor 1.000, median 0, max 0 |
| VUV agreement | 100% (267 voiced) | 98.5% (273 voiced; 6 extra) |
| SRHVal | cor 0.9999, median 6.4e-4, max 2.2e-3 | cor 1.0000, median 8.6e-5, max 2.9e-4 |

### Creak (`trk_creak_vat` / `cvp_detect_creaky_voice`)

Golden: `creak_post` (403), `creak_dec` is all zero (a1 has no creaky frames), so the decision logic cannot be validated on this golden. Golden posterior is tiny (peak about 0.08), so relative error is large for every method.

| path | creak_post cor | median / max abs | creaky frames on (golden 0) |
|---|---|---|---|
| port | 0.546 | 3.9e-4 / 7.9e-2 | 0 |
| covarepr whole signal (`cvp_detect_creaky_voice(x, fs)`) | 0.963 | 3.2e-5 / 2.9e-2 | 0 |
| covarepr segmented (what `trk_covarep_creak` does: pieces of at most 9999 samples) | 0.171 | 1.0e-3 / 6.0e-1 | 40 (9.9% of frames) |

### GCI (`trk_gci_vat` / `cvp_se_vq`)

F0mean: 121.00 Hz both by the VAT rule on the golden f0 and by SRH(50-500) in covarepr, so both inputs give identical covarepr output.

| method | n GCI (golden 430) | hit within 0.5 ms | median timing error | false within 0.5 ms | hit within T0/4 | false within T0/4 |
|---|---|---|---|---|---|---|
| port, own SRH (what `trk_gci_vat` runs) | 467 | 89.1% | 0 ms | 84 | 96.3% | 53 |
| port, golden f0/VUV | 463 | 86.3% | 0 ms | 92 | 96.3% | 49 |
| covarepr `cvp_se_vq(x, fs, 121)` | 430 | 100% | 0 ms after `+1` (0.0625 ms = 1 sample before) | 0 | 100% | 0 |
| vs `GCI_varF0` (425): port var_f0, own SRH | 453 | 78.6% | 0 ms | 119 | 90.4% | 68 |
| vs `GCI_varF0`: port var_f0, golden f0/VUV | 450 | 83.1% | 0 ms | 97 | 91.8% | 59 |
| vs `GCI_varF0`: covarepr fixed-F0 (no var-F0 exists) | 430 | 95.1% | 0.0625 ms | 26 | 99.8% | 6 |

Building blocks: LP residual port cor 1.0000, median 3.1e-5, max 1.3e-3; `cvp_lpcresidual(x, round(.025 fs), round(.005 fs), round(fs/1000)+2)` is exact (0 error). Port MBS vs golden MBS: cor 0.992, median 1.5e-2, max 0.33; that deviation is the likely cause of the port's extra 37 GCIs (not isolated further). covarepr does not expose MBS.

### IAIF (`trk_iaif_vat` / `cvp_iaif_gci`), golden GCI

Golden `g_iaif` is the glottal-flow derivative (the existing tests feed it to the VQ code; covarepr `gd` and port `dg` are compared to it). covarepr was run with its default orders (20, 4) and with the VAT orders (18, 4), each with GCI passed as `GCI/fs` and `(GCI-1)/fs`.

| method | cor | median / max abs | max abs / peak of golden |
|---|---|---|---|
| port `dg` | 0.9938 | 8.8e-4 / 1.7e-2 | 0.104 |
| covarepr default orders | 0.829 | 5.1e-3 / 0.157 | 0.956 |
| covarepr VAT orders (18, 4) | 0.858 | 5.2e-3 / 0.157 | 0.955 |

### Voice quality (`lst_vq_vat` / `cvp_get_vq_params`), golden GCI

| quantity | port, golden g_iaif (VQ code alone) | port end-to-end | covarepr end-to-end (VAT orders) | covarepr VQ on the port's IAIF |
|---|---|---|---|---|
| NAQ | cor 1.0000, max 2.4e-15 | 0.996, med 1.4e-3 | 0.896, med 1.6e-2 | 0.996, med 1.2e-3 |
| QOQ | 1.0000, median 0 (max 1.7e-2, one frame) | 0.971, med 7.5e-3 | 0.836, med 3.0e-2 | 0.966, med 7.5e-3 |
| H1H2 | 0.987, median 3.3e-12 (max 10.2 dB in a few frames) | 0.991, med 0.10 | 0.907, med 0.28 | 0.990, med 0.10 |
| HRF | not comparable | not comparable | not comparable | not comparable |

- HRF: the MATLAB-VAT golden `HRF` is identically 1 (a degenerate output; 1 unique value), so it cannot validate anything. Port HRF spans -0.48 to 1.43; covarepr HRF spans 5 to 148 (a different definition).
- PSP: covarepr returns it (430 rows); neither the VAT golden nor the port has it.
- Golden zeros (undefined): 2 NAQ, 2 QOQ, 8 H1H2.
- covarepr VQ code on identical IAIF input vs the port VQ: NAQ cor 0.9997, QOQ 0.996, H1H2 0.999. The VQ formulas agree; the gap is entirely the IAIF.

### Peak slope (`trk_peakslope_vat` / `cvp_peakslope`)

Section A (one signal, `a1_16k`, 400 frames, against the MATLAB-VAT golden): port cor 1.0000, median error 1.7e-11, max 3.1e-9; covarepr cor 1.0000, median error 5.6e-17, max 3.3e-16.
Section B (nine COVAREP golden cases, largest of the per-case median errors): port 2.2e-11, covarepr 1.7e-16 (the figure quoted in the table above and in NEWS).

### MDQ (`trk_mdq_vat` / `cvp_mdq`)

| method | cor | median / max abs | peak-relative max |
|---|---|---|---|
| port, golden res + GCI | 0.991 | 1.5e-3 / 1.2e-2 | 0.061 |
| covarepr, golden res, `GCI/fs` | 0.899 | 3.0e-3 / 4.9e-2 | 0.259 |
| covarepr, golden res, `(GCI-1)/fs` | 1.000 | 0 / 0 | 0 |
| covarepr composed from the signal only (`cvp_se_vq` +1, `cvp_lpcresidual`, `(GCI-1)/fs`) | 1.000 | 0 / 0 (identical GCI set) | 0 |

## B. The 9 COVAREP goldens: port vs covarepr (and each vs the MATLAB-COVAREP golden)

Reference there is MATLAB-COVAREP, not VAT. covarepr reproduces it exactly for pitch, IAIF, VQ and peakslope; so "port vs covarepr" equals "port vs COVAREP" for those. Table: minimum / median over cases of the per-case cor, and the largest per-case median error, for port vs covarepr (`Bagg.csv` has all rows; windows of 4000-22050 samples give few frames, so min cor is noisy).

| function | port vs covarepr | covarepr vs golden |
|---|---|---|
| pitch f0 (voiced frames, 9 cases) | median cor 0.71 (min -0.33 on short cases), largest median error 1 Hz | exact (cor 1, error 0) |
| pitch VUV | agreement min 98.4% (8 of 9 cases 100%; creak_8k 98.4%) | 100% |
| pitch SRHVal | median cor 0.986, largest median error 3.2e-3 | 5.6e-17 |
| creak posterior | median cor 0.26 (min -0.14), largest median error 0.39 | exact on the 4 cases below 10000 samples (cor 1.0000, a1_8k, noise_16k, creak_8k at 1e-15; vowel_12k 5e-7); a1_win_44k_16 0.72, a32b/a64b 0.73, vowel_16k 0.68 (documented `filtfilt`/IIR quirks); stereo_22k: covarepr errors ("frame and window lengths differ"), golden also has no creak there |
| creak decision | port misses all 20 creaky frames of noise_16k and agrees 92.8% on creak_8k | exact (100%) |
| GCI, `cvp_se_vq` (SRH F0mean) vs port SE-VQ | hit within 0.5 ms 0.77-0.98 on 7 cases (creak_8k 0.10: port 70 GCIs vs 41); within T0/4 0.91-1.00 on 7 cases | no SE-VQ golden exists; `gci_sedreams` is a different algorithm, so GCI vs the COVAREP `gci` golden is informational only (both methods 0-23% hit on 0.5 ms) |
| IAIF derivative (peak-normalised) | median cor 0.954, min 0.868 | exact |
| NAQ, QOQ, H1H2 | median cor 0.76, 0.72, 0.87 (min -0.99 for QOQ on a short case) | exact (all 8 cases) |
| peakslope | cor 1.0000, largest median error 2.2e-11 | 1.7e-16 |
| MDQ (same covarepr residual and GCI into both) | median cor 0.998, min 0.935, largest median error 9e-3 | no MDQ golden |

Caveats for B: the port's IAIF is called with the golden `p_vt`, but its glottal-source order is fixed at 4 while the golden `p_gl` is 2*round(fs/4000) (4 at 8 kHz, 8 at 16 kHz, 22 at 44.1 kHz), so the IAIF gaps in B include that order mismatch, which is by design; the port is given integer GCI samples while covarepr is given `GCI/fs` as the COVAREP script does (a 1-sample offset in convention, immaterial for IAIF/VQ per section A).

## C. Exports vs internals (a1.rds as 16 kHz wav)

`trk_pitch_vat` f0 identical, srh_val max diff 7.7e-8; `trk_creak_vat` creak_pp max diff 2.8e-9; `trk_gci_vat` and `lst_vq_vat` return the same 467 GCIs as the internal; `trk_iaif_vat` peak-normalised derivative max diff 3.8e-7 (the export peak-normalises the input); `trk_peakslope_vat` max diff 1.6e-7. `trk_mdq_vat` returns 403 frames: it interpolates per-GCI MDQ onto a 10 ms grid (`stats::approx` on GCI times), so a covarepr replacement must reproduce that resampling; golden mdq is per GCI.

## What has no covarepr counterpart

| VAT export | no counterpart for |
|---|---|
| `trk_pitch_vat` | `target_sr` resampling inside the export (covarepr works at the file rate); 10 ms grid starts at 0 with 5 padding frames in MATLAB-VAT, covarepr starts at 0.05 s and has none (offset/padding is a wrapper job). |
| `trk_creak_vat` | `cvp_detect_creaky_voice` | KEEP | The replacement that exists (`trk_covarep_creak`, segmented to 9999 samples) is worse than the port on the only golden quantity (creak_post cor 0.17 vs 0.55; 40 false creaky frames, 9.9%, where golden has 0). The `filtfilt` quirk explains the gap but does not make a worse replacement acceptable. `creak_dec` is all zero in the golden, so decisions are unvalidated. Would flip to DELETE if the segmentation/`filtfilt` limit is fixed upstream, or the owner accepts the degradation. |
| `trk_gci_vat` | `cvp_se_vq` (+ `cvp_lpcresidual`) | DELETE-after-B2 (needs `trk_covarep_gci_se_vq`) | covarepr reproduces MATLAB-VAT GCI exactly (430/430 after a 1-sample index shift); the port has 467 GCIs, 89% hit. Loses `var_f0`, `use_creak`, the `residual` track (recoverable via `cvp_lpcresidual`), MBS and `F0max`. Covarepr fixed-F0 is closer to `GCI_varF0` than the port's var-F0 (95.1% vs 78.6% hit within 0.5 ms). The exactness rests on one file and one F0mean (121 Hz). |
| `trk_iaif_vat` | the VAT IAIF itself (704-tap FIR high-pass, GCI-synchronous LPC at orders p, 1, 4). `cvp_iaif_gci` is a different method. No `p` equivalence beyond `p_vt`. |
| `lst_vq_vat` | the VAT IAIF as above; HRF has a different definition (VAT golden HRF is degenerate); covarepr also gives PSP. |
| `trk_peakslope_vat` | `cvp_peakslope` (existing `trk_peakslope`) | DELETE | covarepr 1.7e-16 vs 2.2e-11 for the port (largest per-case median error against the 9 COVAREP goldens, section B); both cor 1.0. See parity note below. |
| `trk_mdq_vat` | `cvp_mdq` (+ composition below) | DELETE-after-B2 (needs `trk_covarep_mdq`) | covarepr is exact (0 error) on MATLAB-VAT mdq with zero-based GCI times; composed from the signal alone also 0 error. |

## Peakslope wrapper parity (for the NEWS old-to-new row)

Checked from code (`R/ssff_voiceanalysis_peakslope.R` vs `R/ssff_cpp_covarep_peakslope.R`), numerics measured above:
- Numerics: equal (cor 1.0, port-vs-covarepr max 3.1e-9 on a1; 9 COVAREP cases max 4.1e-11).
- Track name: `peak_slope` (VAT) becomes `peakslope` (`trk_peakslope`); both REAL32, one track, 100 Hz (covarepr derives the rate from frame times, 100 Hz unless 10 ms is not a whole number of samples).
- Start time: VAT sets `startTime = beginTime`; `trk_peakslope` sets `beginTime + first frame time` (frames start at 0.02 s). Same 400 frames on a1.
- Parameters: neither function exposes any beyond the file/window arguments; `explicitExt` default changes from the VAT extension to `psl`.
- NEWS row: `trk_peakslope_vat()` removed, use `trk_peakslope()` (track `peakslope`, first-frame start time).

## Exact compositions for B2

All on a mono signal `x` (full-scale), rate `fs`; covarepr times in seconds, zero-based.

```r
# F0mean as .cvp_gci_pipeline does it (COVAREP script rule)
srh   <- covarepr::cvp_pitch_srh(x, fs, 50, 500, 10)
v     <- srh$F0s > 50 & srh$F0s < 500 & srh$VUVDecisions == 1
F0m   <- median(srh$F0s[v])                                  # 121.00 on a1
# SE-VQ GCI (identical to MATLAB-VAT SE_VQ on a1: 430/430)
gci   <- round(as.numeric(covarepr::cvp_se_vq(x, fs, F0m)) * fs) + 1      # 1-based samples
# residual (exact)
res   <- covarepr::cvp_lpcresidual(x, round(0.025 * fs), round(0.005 * fs), round(fs / 1000) + 2)$res
# MDQ (exact; zero-based times). B2 must use cvp_se_vq as above, NOT .cvp_gci_pipeline() (it calls cvp_gci_sedreams,
# a different algorithm); this overrides the conflicting B2 text in the leverage plan.
mdq   <- covarepr::cvp_mdq(res, fs, (gci - 1) / fs)[, "mdq"]               # per GCI
# trk_mdq_vat 10 ms grid, to reproduce exactly:
#   n_frames <- max(1L, floor(length(x) / round(0.010 * fs)))
#   target_t <- seq(0, by = 0.010, length.out = n_frames)
#   mdq_t    <- stats::approx((gci - 1) / fs, mdq, xout = target_t, rule = 2)$y; mdq_t[is.na(mdq_t)] <- 0
#   100 Hz REAL32 track "mdq", startTime = beginTime. B2 must test against trk_mdq_vat's 403-frame output on a1.
# peakslope
ps    <- covarepr::cvp_peakslope(x, fs)[, "slope"]
# creak: pieces of at most 9999 samples, as .cvp_creak_segmented(); whole-signal covarepr is closer to MATLAB-VAT on long files but deviates from MATLAB-COVAREP above 10000 samples
```

## Caveats

- The reference for A is MATLAB-VAT (Kane). COVAREP and VAT diverge by design in places (SRH VUV rule, creak decision logic, GCI definition); the study judges VAT-port-equivalent behaviour against MATLAB-VAT, not against COVAREP. Section B checks the other direction.
- covarepr `se_vq` equals MATLAB-VAT SE_VQ exactly on a1 (one file, fixed F0). The port deviates; its MBS differs from MATLAB-VAT, which is a port fidelity problem, not a design choice.
- One 16 kHz recording (a1) carries the MATLAB-VAT evidence. `creak_dec` is all zero there, `HRF` is degenerate, there is no `PSP`; those quantities are unvalidated against VAT.
- B cases are 4000-22050 samples; per-case correlations on 20-100 frames are noisy and several negative min cor values come from near-constant short segments.
- `pair_lag` aligns by the lag that minimises the mean absolute difference (max 12 frames for pitch, 3 for creak, 2 for peakslope), which can flatter a method slightly; chosen lags are in the CSVs (`lag`).
- Verdicts are for functionality equal to the golden; user-facing option loss (`var_f0`, `use_creak`, `threshold`, `target_sr`) is separate from numerical closeness and is the owner's call at B3.
