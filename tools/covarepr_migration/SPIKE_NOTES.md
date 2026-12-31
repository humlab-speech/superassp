# Task 0 spike notes

## Provenance
- Old install: superassp 3.3.1 @ 4f562d52, scratch only. Baseline: 13 functions x 14 sample files, all ran (no errors).
- Samples: `inst/samples/sustained` has 14 files (nsp 8 kHz; rest 44.1 kHz; 16/24/32-bit, mp3/ogg/mp4 lossy). `inst/samples/sentences` is empty.
- covarepr 0.1.0, HEAD 3bcde506c2cf0a83d9c1610dd6a143773905049c. COVAREP checkout: `../covarep`.
- MATLAB: R2025b is on `/Volumes/Fredrik_Nylen_0705853304/...` (mounted); `run.sh fx_selftest` exits 0 (it rewrites covarepr `tests/fixtures/selftest/basic/manifest.json`; reverted).

## D5: `trk_covarep_iaif` default = `method = "gci"` (confirmed)
`COVAREP_feature_extraction.m` and `..._formant_extraction_perfile.m` both call
`iaif_gci(x, fs, GCI/fs, p_vt, p_gl, d, hpfilt)`. `iaif_ola` appears only in `howtos/HOWTO_glottalsource.m`.
Defaults: `p_gl = 2*round(fs/4000)`, `p_vt = 2*round(fs/2000)+4`, `d = 0.99`, `hpfilt = 1`.

## COVAREP per-file pipeline (what wrappers must reproduce)
1. mono: channel 1; `polarity = polarity_reskew(x, fs); x = polarity*x`.
2. `pitch_srh(x, fs, F0min=50, F0max=500, hop=sample_rate*1000)` (hop default 10 ms). `F0med = median(f0[f0>50 & f0<500 & vuv==1])`.
3. `GCI = gci_sedreams(x, fs, F0med, 1)` (polarity arg fixed to 1 after correction). Then `round(GCI*fs)`, drop `<1`/NaN/Inf, **drop GCIs where `VUV_int(GCI) < .5`** (VUV interpolated to every sample via `interp1(round(srh_time*fs), vuv, 1:length(x))`, NaN -> 0), `unique()`.
4. `iaif_gci(x, fs, GCI/fs, ...)` -> `get_vq_params(g, gd, fs, GCI/fs)`; `mdq(res, fs, GCI/fs)` with `res = lpcresidual(x, 0.025*fs, 0.005*fs, fs/1000+2)`.
5. `peakslope(x, fs)`; `detect_creaky_voice(x, fs)` in try/catch (zeros on error).
6. Frame grid: `feature_sampling = round(sample_rate/2*fs) : round(sample_rate*fs) : length(x)`; features `interp1` onto it from `time*fs` (samples). Perfile script additionally clamps `srh_f0 <= F0min` to F0min and sets `srh_f0==0 -> 100` before `sin_analysis`.
7. `env_te` serves the MCEP chain only: `hspec2spec(frames.S)` -> `env_te(spec, order)` with `order = round(0.5*fs/f0)` per frame (grouped by unique order) -> `hspec2fwcep(..., fs, 24)` (MCEP_ord = 24). Frames come from `sin_analysis` (dftlen 4096, fharmonic, use_ls false) on the SRH f0 track, not from fixed 30/5 ms windows. The in-tree `trk_covarep_env_te` (frameSize 30, frameShift 5, cep_order 24) therefore has no COVAREP counterpart; Task 9 must decide input chain (sin_analysis + hspec2spec) vs. plain spectra.
8. HMPD: `hmpd_analysis_features(frames, fs, opt)` with amp_enc_method 2, amp_log, amp_order 39, pdd_log pdd_order 12, pdm_log pdm_order 24, usemex false.
Impact on tasks: Task 5 must apply voiced-GCI filtering and `unique`; Task 6/7 pass `p_vt`/`p_gl` as above; Task 9 env_te input chain as in item 7; time conventions as in Review Focus 6.

## D7 (creak)
covarepr `cvp_detect_creaky_voice` runs on 177960 samples (44.1 kHz, a1.wav; 403 rows) and on 9000 samples (20 rows) without error. Only parity (filtfilt, QUIRKS.md line 127) degrades >= 10000 samples; segmenting per D7 is feasible. Output: `creak_pp`, `creak_bin` (n x 2; column 2 = 1-based sample number).

## D9 (gfmiaif)
`cvp_gfmiaif` absent from covarepr 0.1.0 exports (only `cvp_gfm_spec_lf`). Baseline for old `trk_gfmiaif` recorded. Task 10b stays blocked on Task G.

## Misc
`cvp_pitch_srh` returns `F0s, VUVDecisions, SRHVal, time`. `cvp_polarity_reskew(x, fs)` returns +/-1. `cvp_hspec2fwcep`/`cvp_hspec2spec` are not exported (only `cvp_spec2hspec`, `cvp_gba2hspec`): env_te MCEP chain cannot be reproduced from exports alone.
