# covarepr delta report v2 (Task A4)

Re-measurement of `planning/2026-12-13-covarepr-delta.md` (v1) on the final branch code. Driver: `tools/covarepr_migration/delta_report.R` (extended: env_te on all nine goldens, new `trk_covarep_mdq` / `trk_covarep_gci_se_vq`, `TAGS=new` timing, adaptive run count). Characterisation, not a gate.

## Setup

- superassp: branch `covarepr-leverage`, HEAD `e1c6157d`, installed with `R CMD INSTALL` from `git archive HEAD` using `R_MAKEVARS_USER` with `CFLAGS/CXXFLAGS/CXX17FLAGS=-O2` (so superassp C++ is -O2, not load_all -O0).
- covarepr 0.3.0 (release commit `d7f38881`), installed -O2, FFTW backend.
- R 4.6.1 (2026-06-24), Apple M1 Pro, 10 cores, Darwin 27.3.0 arm64, 2026-12-31. One machine; machine not idle (background system processes, no heavy user job observed).
- Threads: `getOption("covarepr.threads")` is NULL, i.e. covarepr's package default of 2 (OpenMP across outputs; output bit-identical for any thread count per covarepr's NEWS). The timing script also sets `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` = 1 before loading, as in v1; it does not set the covarepr option, so covarepr ran with its 2 threads. Wrappers unchanged.
- Inputs identical to v1: 4 s `a1.wav` (44.1 kHz), `parallel = FALSE`; metrics on the nine golden cases. env_te, mdq and gci_se_vq are called on the original window (they apply polarity themselves).
- Old code (3.3.1) was NOT re-run: its metrics and times are those of v1. Old/new ratios below divide v2 new times by v1 old times (different sessions), so they are indicative only.
- Not re-run: MATLAB long creak reference and the 4 s creak/VAD proxy tables (a1_full_44k); wrapper code for those functions is unchanged apart from the C1 batch refactor, and the nine-case creak tables below are unchanged in agreement.

## Findings

- No v1 delta metric regressed. Polarity 9/9, SRH 0 % disagreement, GCI 0 ms / 0 misses, IAIF (gci and ola) normalised RMS 0, `lst_covarep_vq` <= 2.1e-16 relative, VQ-GCI <= 5.8e-16, peak slope <= 9.8e-16, VAD MAE <= 1.3e-14, CGDZP 100 % exact. These are tighter than v1 (v1 bounds 1e-11 to 1e-10), consistent with covarepr 0.3.0 / FFTW.
- Creak (segmented default): decisions 100 % identical on every case; posterior MAE 0.0104 on a1_win (v1 0.002-0.010), 0.003 on a32b/a64b, 0.0023 on vowel_16k; `segment = FALSE` 1e-16 on the a1 windows and 5.1e-4 (max 2.2e-3) on vowel_16k, as in v1.
- HMPD: unchanged. Seed 1: PDM 0.0122 rad off, PDD 7.1e-4; with MATLAB draws replayed AE 1.3e-14, PDM 3.3e-14, PDD 9e-11.
- New wrappers vs MATLAB goldens: env_te (MCEP chain) max |diff| 3.55e-15 on all nine cases; gci_se_vq GCI sample indices identical on all six cases; mdq max |diff| 0 on five cases and 0.0126 on a1_win_44k_16 (known upstream `cvp_lpcresidual` deviation, pinned in `test-covarep-mdq-gci.R`).
- Timing (below): HMPD about 340 s (v1 501 s; this comparison is confounded: v1 was one run, 1 thread, on a loaded machine, v2 has 2 threads, so do not read it as a speed-up), env_te 0.69 s (v1 19 s with the substitute implementation, which was replaced by the MCEP chain in A3, so not like-for-like), mdq 0.48 s, gci_se_vq 0.34 s.

## Timing (4 s a1.wav, covarepr 0.3.0, covarepr.threads default 2, superassp -O2)

Median of 7 timed runs after one warm-up (`bench::mark`), except `trk_hmpd`: warm-up 337 s plus one timed run 342 s (two runs, not three; each takes ~6 min). One machine.

| function | v2 new median s | v1 new s | v1 old s | v2 new / v1 old |
|---|---|---|---|---|
| lst_polarity | 0.201 | 0.381 | 1.37 | 0.15 |
| trk_pitch_srh | 0.106 | 0.156 | 0.233 | 0.45 |
| lst_covarep_gci_sedreams | 0.408 | 0.48 | 0.824 | 0.50 |
| trk_covarep_iaif | 0.653 | 0.583 | 0.243 | 2.7 |
| lst_covarep_vq | 1.01 | 1.23 | 0.225 | 4.5 |
| trk_covarep_vq_gci | 1.02 | 0.974 | 1.29 | 0.79 |
| trk_peakslope | 0.0843 | 0.71 | 2.32 | 0.036 |
| trk_covarep_creak | 0.450 | 0.815 | 0.363 | 1.24 |
| trk_covarep_vad_drugman | 0.101 | 0.153 | 0.103 | 0.98 |
| trk_formant_cgdzp | 0.0765 | 0.107 | 0.727 | 0.11 |
| trk_hmpd | 342 (337 warm-up) | 501 | 0.872 | 392 |
| trk_covarep_env_te | 0.688 | 19 | 0.111 | 6.2 (old is a different computation) |
| trk_covarep_mdq | 0.476 | - | - | - |
| trk_covarep_gci_se_vq | 0.341 | - | - | - |

v1 columns are quoted from the v1 report (single thread, loaded machine, different covarepr), not re-measured.

## Tables (new only; old columns say "not run")


### polarity (agree with MATLAB, +/-1)

| case | got old | got new | ref old | ref new |
|---|---|---|---|---|
| a1_win_44k_16 | (not run) | -1 |  | -1 |
| a32b_win_44k_32 | (not run) | -1 |  | -1 |
| a64b_win_44k_24 | (not run) | -1 |  | -1 |
| a1_8k | (not run) | 1 |  | 1 |
| vowel_12k | (not run) | 1 |  | 1 |
| vowel_16k | (not run) | 1 |  | 1 |
| noise_16k | (not run) | -1 |  | -1 |
| stereo_22k | (not run) | -1 |  | -1 |
| creak_8k | (not run) | 1 |  | 1 |

### SRH (matched frames; voicing disagreement %; gross F0 error >20 % among jointly voiced %)

| case | n_c old | n_c new | n_ref old | n_ref new | matched old | matched new | vuv_dis_pct old | vuv_dis_pct new | gross_pct old | gross_pct new |
|---|---|---|---|---|---|---|---|---|---|---|
| a1_win_44k_16 | (not run) | 16 |  | 16 |  | 16 |  | 0 |  | 0 |
| a32b_win_44k_32 | (not run) | 41 |  | 41 |  | 41 |  | 0 |  | 0 |
| a64b_win_44k_24 | (not run) | 41 |  | 41 |  | 41 |  | 0 |  | 0 |
| a1_8k | (not run) | 41 |  | 41 |  | 41 |  | 0 |  | 0 |
| vowel_12k | (not run) | 21 |  | 21 |  | 21 |  | 0 |  | 0 |
| vowel_16k | (not run) | 91 |  | 91 |  | 91 |  | 0 |  | 0 |
| noise_16k | (not run) | 16 |  | 16 |  | 16 |  | 0 |  | NA |
| stereo_22k | (not run) | 21 |  | 21 |  | 21 |  | 0 |  | 0 |
| creak_8k | (not run) | 61 |  | 61 |  | 61 |  | 0 |  | 0 |

### GCI (nearest-neighbour timing error vs MATLAB GCIs, ms)

| case | n_c old | n_c new | n_ref old | n_ref new | med_ms old | med_ms new | max_ms old | max_ms new | miss_gt1ms old | miss_gt1ms new |
|---|---|---|---|---|---|---|---|---|---|---|
| a1_win_44k_16 | (not run) | 18 |  | 18 |  | 0 |  | 0 |  | 0 |
| a32b_win_44k_32 | (not run) | 48 |  | 48 |  | 0 |  | 0 |  | 0 |
| a64b_win_44k_24 | (not run) | 48 |  | 48 |  | 0 |  | 0 |  | 0 |
| a1_8k | (not run) | 48 |  | 48 |  | 0 |  | 0 |  | 0 |
| vowel_12k | (not run) | 22 |  | 22 |  | 0 |  | 0 |  | 0 |
| vowel_16k | (not run) | 109 |  | 109 |  | 0 |  | 0 |  | 0 |
| noise_16k | (MATLAB gci failed; old: not run) | (MATLAB gci failed; new: 0 GCIs) |  |  |  |  |  |  |  |  |
| stereo_22k | (not run) | 24 |  | 24 |  | 0 |  | 0 |  | 0 |
| creak_8k | (not run) | 33 |  | 33 |  | 0 |  | 0 |  | 0 |

### IAIF glottal flow / derivative (default method = gci; normalised RMS error; _gain = after best scalar gain)

| case | n_c old | n_c new | n_ref old | n_ref new | nrms_g old | nrms_g new | nrms_gd old | nrms_gd new | nrms_g_gain old | nrms_g_gain new | gain_g old | gain_g new |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a1_win_44k_16 | (not run) | 11025 |  | 11025 |  | 0 |  | 0 |  | 0 |  | 1 |
| a32b_win_44k_32 | (not run) | 22050 |  | 22050 |  | 0 |  | 0 |  | 0 |  | 1 |
| a64b_win_44k_24 | (not run) | 22050 |  | 22050 |  | 0 |  | 0 |  | 0 |  | 1 |
| a1_8k | (not run) | 4000 |  | 4000 |  | 0 |  | 0 |  | 0 |  | 1 |
| vowel_12k | (not run) | 3600 |  | 3600 |  | 0 |  | 0 |  | 0 |  | 1 |
| vowel_16k | (not run) | 16000 |  | 16000 |  | 0 |  | 0 |  | 0 |  | 1 |
| noise_16k | (no MATLAB iaif_gci (fewer than 2 GCIs)) | (no MATLAB iaif_gci (fewer than 2 GCIs)) |  |  |  |  |  |  |  |  |  |  |
| stereo_22k | (not run) | 6615 |  | 6615 |  | 0 |  | 0 |  | 0 |  | 1 |
| creak_8k | (not run) | 5600 |  | 5600 |  | 0 |  | 0 |  | 0 |  | 1 |

### IAIF method = 'ola' (new only; old has no equivalent)

| case | nrms_g old | nrms_g new | nrms_gd old | nrms_gd new |
|---|---|---|---|---|
| a1_8k | - | 0 | - | 0 |
| vowel_16k | - | 0 | - | 0 |
| noise_16k | - | 0 | - | 0 |

### lst_covarep_vq (relative error of the 5 VQ medians; glottal-flow max; derivative peak; NA counts)

| case | max_rel_vq old | max_rel_vq new | n_na_vq old | n_na_vq new | n_na_ref old | n_na_ref new | rel_gf_max old | rel_gf_max new | rel_gd_peak old | rel_gd_peak new |
|---|---|---|---|---|---|---|---|---|---|---|
| a1_win_44k_16 | (not run) | 0 |  | 0 |  | 0 |  | 0 |  | 0 |
| a32b_win_44k_32 | (not run) | 2.07e-16 |  | 0 |  | 0 |  | 0 |  | 0 |
| a64b_win_44k_24 | (not run) | 2.07e-16 |  | 0 |  | 0 |  | 0 |  | 0 |
| a1_8k | (not run) | 0 |  | 0 |  | 0 |  | 0 |  | 0 |
| vowel_12k | (not run) | 0 |  | 0 |  | 0 |  | 0 |  | 0 |
| vowel_16k | (not run) | 0 |  | 0 |  | 0 |  | 0 |  | 0 |
| noise_16k | (no MATLAB VQ (no iaif_gci)) | (no MATLAB VQ (no iaif_gci)) |  |  |  |  |  |  |  |  |
| stereo_22k | (not run) | 0 |  | 0 |  | 0 |  | 0 |  | 0 |
| creak_8k | (not run) | 1.82e-16 |  | 0 |  | 0 |  | 0 |  | 0 |

### trk_covarep_vq_gci (track error normalised by MATLAB track max, over the five tracks)

| case | n_c old | n_c new | n_ref old | n_ref new | max_nerr old | max_nerr new | med_nerr old | med_nerr new |
|---|---|---|---|---|---|---|---|---|
| a1_win_44k_16 | (not run) | 25 |  | 25 |  | 0 |  | 0 |
| a32b_win_44k_32 | (not run) | 50 |  | 50 |  | 2.31e-16 |  | 0 |
| a64b_win_44k_24 | (not run) | 50 |  | 50 |  | 2.31e-16 |  | 0 |
| a1_8k | (not run) | 50 |  | 50 |  | 1.47e-16 |  | 0 |
| vowel_12k | (not run) | 30 |  | 30 |  | 5.75e-16 |  | 0 |
| vowel_16k | (not run) | 100 |  | 100 |  | 0 |  | 0 |
| noise_16k | (no MATLAB VQ (no iaif_gci)) | (no MATLAB VQ (no iaif_gci)) |  |  |  |  |  |  |
| stereo_22k | (not run) | 31 |  | 31 |  | 7.11e-17 |  | 0 |
| creak_8k | (not run) | 70 |  | 70 |  | 2.81e-16 |  | 0 |

### peakslope (max abs error / max |MATLAB|)

| case | n_c old | n_c new | n_ref old | n_ref new | max_nerr old | max_nerr new | max_abs old | max_abs new |
|---|---|---|---|---|---|---|---|---|
| a1_win_44k_16 | (not run) | 22 |  | 22 |  | 4.2e-16 |  | 2.22e-16 |
| a32b_win_44k_32 | (not run) | 47 |  | 47 |  | 4.08e-16 |  | 2.22e-16 |
| a64b_win_44k_24 | (not run) | 47 |  | 47 |  | 4.08e-16 |  | 2.22e-16 |
| a1_8k | (not run) | 47 |  | 47 |  | 9.84e-16 |  | 1.94e-16 |
| vowel_12k | (not run) | 27 |  | 27 |  | 4.53e-16 |  | 8.33e-17 |
| vowel_16k | (not run) | 97 |  | 97 |  | 6.1e-16 |  | 1.67e-16 |
| noise_16k | (not run) | 22 |  | 22 |  | 3.07e-16 |  | 4.16e-17 |
| stereo_22k | (not run) | 26 |  | 26 |  | 5.04e-16 |  | 2.22e-16 |
| creak_8k | (not run) | 67 |  | 67 |  | 8.1e-16 |  | 1.39e-16 |

### creak (new = segmented default; decision agreement and posterior MAE / max vs MATLAB single call)

| case | n_c old | n_c new | n_ref old | n_ref new | bin_agree_pct old | bin_agree_pct new | bestlag_pct old | bestlag_pct new | pp_mae old | pp_mae new | pp_max old | pp_max new |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a1_win_44k_16 | (not run) | 25 |  | 25 |  | 100 |  | 100 |  | 0.0104 |  | 0.0395 |
| a32b_win_44k_32 | (not run) | 50 |  | 50 |  | 100 |  | 100 |  | 0.00305 |  | 0.0248 |
| a64b_win_44k_24 | (not run) | 50 |  | 50 |  | 100 |  | 100 |  | 0.00305 |  | 0.0248 |
| a1_8k | (not run) | 50 |  | 50 |  | 100 |  | 100 |  | 8.62e-18 |  | 2.78e-17 |
| vowel_12k | (not run) | 30 |  | 30 |  | 100 |  | 100 |  | 7.56e-07 |  | 3.13e-06 |
| vowel_16k | (not run) | 100 |  | 100 |  | 100 |  | 100 |  | 0.00231 |  | 0.0429 |
| noise_16k | (not run) | 25 |  | 25 |  | 100 |  | 100 |  | 8.99e-17 |  | 2.22e-16 |
| stereo_22k | (no MATLAB creak output) | (no MATLAB creak output) |  |  |  |  |  |  |  |  |  |  |
| creak_8k | (not run) | 70 |  | 70 |  | 100 |  | 100 |  | 2.26e-16 |  | 7.22e-16 |

### creak segment = FALSE (new; one call on the whole signal, >= 10000 samples only)

| case | bin_agree_pct old | bin_agree_pct new | pp_mae old | pp_mae new | pp_max old | pp_max new |
|---|---|---|---|---|---|---|
| a1_win_44k_16 | - | 100 | - | 4.58e-17 | - | 1.67e-16 |
| a32b_win_44k_32 | - | 100 | - | 2.18e-17 | - | 5.9e-17 |
| a64b_win_44k_24 | - | 100 | - | 2.18e-17 | - | 5.9e-17 |
| vowel_16k | - | 100 | - | 0.000507 | - | 0.00222 |

### VAD (mean abs probability error vs MATLAB, per track)

| case | n_c old | n_c new | n_ref old | n_ref new | mae_final old | mae_final new | mae_mfcc old | mae_mfcc new | mae_sadjadi old | mae_sadjadi new | mae_new old | mae_new new |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a1_win_44k_16 | (not run) | 22 |  | 22 |  | 1.22e-15 |  | 1.09e-15 |  | 4.07e-15 |  | 3.79e-17 |
| a32b_win_44k_32 | (not run) | 47 |  | 47 |  | 3.95e-15 |  | 4.75e-16 |  | 1.29e-14 |  | 2.13e-17 |
| a64b_win_44k_24 | (not run) | 47 |  | 47 |  | 3.95e-15 |  | 4.75e-16 |  | 1.29e-14 |  | 2.13e-17 |
| a1_8k | (not run) | 47 |  | 47 |  | 5.51e-15 |  | 7.36e-16 |  | 5.53e-15 |  | 6.14e-17 |
| vowel_12k | (not run) | 27 |  | 27 |  | 5.09e-16 |  | 2.95e-16 |  | 2.33e-15 |  | 2.15e-16 |
| vowel_16k | (not run) | 97 |  | 97 |  | 1.29e-15 |  | 6.55e-16 |  | 3.25e-15 |  | 3.67e-16 |
| noise_16k | (not run) | 22 |  | 22 |  | 2.61e-17 |  | 4e-16 |  | 3.12e-17 |  | 1.29e-17 |
| stereo_22k | (not run) | 27 |  | 27 |  | 7.65e-16 |  | 7.97e-16 |  | 3.1e-15 |  | 4.02e-17 |
| creak_8k | (not run) | 67 |  | 67 |  | 2.46e-17 |  | 5.74e-16 |  | 1.02e-17 |  | 1.46e-17 |



### formant CGDZP (abs Hz error vs MATLAB over matched frames x 5 formants)

| case | n_c old | n_c new | n_ref old | n_ref new | med_abs_hz old | med_abs_hz new | p90_abs_hz old | p90_abs_hz new | exact_pct old | exact_pct new |
|---|---|---|---|---|---|---|---|---|---|---|
| a1_win_44k_16 | (not run) | 22 |  | 22 |  | 0 |  | 0 |  | 100 |
| a32b_win_44k_32 | (not run) | 47 |  | 47 |  | 0 |  | 0 |  | 100 |
| a64b_win_44k_24 | (not run) | 47 |  | 47 |  | 0 |  | 0 |  | 100 |
| a1_8k | (not run) | 47 |  | 47 |  | 0 |  | 0 |  | 100 |
| vowel_12k | (not run) | 27 |  | 27 |  | 0 |  | 0 |  | 100 |
| vowel_16k | (not run) | 97 |  | 97 |  | 0 |  | 0 |  | 100 |
| noise_16k | (not run) | 22 |  | 22 |  | 0 |  | 0 |  | 100 |
| stereo_22k | (not run) | 26 |  | 26 |  | 0 |  | 0 |  | 100 |
| creak_8k | (not run) | 67 |  | 67 |  | 0 |  | 0 |  | 100 |

### env_te (MCEP chain; max |R - MATLAB mcep golden|, all nine cases)

| case | n_c old | n_c new | n_ref old | n_ref new | max_abs old | max_abs new |
|---|---|---|---|---|---|---|
| a1_win_44k_16 | - | 16 | - | 16 | - | 3.55e-15 |
| a32b_win_44k_32 | - | 41 | - | 41 | - | 3.55e-15 |
| a64b_win_44k_24 | - | 41 | - | 41 | - | 3.55e-15 |
| a1_8k | - | 41 | - | 41 | - | 1.78e-15 |
| vowel_12k | - | 21 | - | 21 | - | 1.78e-15 |
| vowel_16k | - | 91 | - | 91 | - | 1.78e-15 |
| noise_16k | - | 16 | - | 16 | - | 1.78e-15 |
| stereo_22k | - | 21 | - | 21 | - | 3.55e-15 |
| creak_8k | - | 61 | - | 61 | - | 1.78e-15 |

### gci_se_vq (GCI sample indices identical to MATLAB se_vq)

| case | n_c old | n_c new | n_ref old | n_ref new | identical_gci old | identical_gci new |
|---|---|---|---|---|---|---|
| a1_win_44k_16 | - | 29 | - | 29 | - | TRUE |
| a1_8k | - | 60 | - | 60 | - | TRUE |
| vowel_12k | - | 33 | - | 33 | - | TRUE |
| vowel_16k | - | 120 | - | 120 | - | TRUE |
| stereo_22k | - | 35 | - | 35 | - | TRUE |
| creak_8k | - | 41 | - | 41 | - | TRUE |

### mdq (100 Hz track vs approx() of the MATLAB per-GCI MDQ; max abs; a1_win_44k_16 has the known upstream lpcresidual deviation)

| case | n_c old | n_c new | n_ref old | n_ref new | max_abs old | max_abs new |
|---|---|---|---|---|---|---|
| a1_win_44k_16 | - | 25 | - | 29 | - | 0.0126 |
| a1_8k | - | 50 | - | 60 | - | 0 |
| vowel_12k | - | 30 | - | 33 | - | 0 |
| vowel_16k | - | 100 | - | 120 | - | 0 |
| stereo_22k | - | 30 | - | 35 | - | 0 |
| creak_8k | - | 70 | - | 41 | - | 0 |

### HMPD (vowel_16k)

- hmpd old: not run
- hmpd (seed 1) new: f0_max_abs=   0, ae_nerr=1.3e-14, pdm_mod2pi_max=0.0122, pdd_interior_nerr=0.000709, pdd_all_finite=TRUE
- hmpd (MATLAB draws replayed) new: f0_max_abs=   0, ae_nerr=1.3e-14, pdm_mod2pi_max=3.25e-14, pdd_interior_nerr=9e-11, pdd_all_finite=TRUE

### lst_covarep_vq relative error by field across cases (median / max over cases)

- old: glottal_flow_max NA/NA; glottal_flow_min NA/NA; glottal_derivative_peak NA/NA; NAQ NA/NA; QOQ NA/NA; H1_H2 NA/NA; HRF NA/NA; PSP NA/NA
- new: glottal_flow_max    0/   0; glottal_flow_min    0/   0; glottal_derivative_peak    0/   0; NAQ    0/2.07e-16; QOQ    0/   0; H1_H2    0/   0; HRF    0/1.82e-16; PSP    0/   0

### timing v2 (4 s a1.wav, 44.1 kHz, covarepr 0.3.0, parallel = FALSE; superassp C++ from the installed -O2 copy; median seconds)

| function | warm-up s | median s | min s | timed runs | timer |
|---|---|---|---|---|---|
| lst_polarity | 0.251 | 0.201 | 0.199 | 7 | bench::mark |
| trk_pitch_srh | 0.125 | 0.106 | 0.104 | 7 | bench::mark |
| lst_covarep_gci_sedreams | 0.432 | 0.408 | 0.406 | 7 | bench::mark |
| trk_covarep_iaif | 0.671 | 0.653 | 0.653 | 7 | bench::mark |
| lst_covarep_vq | 1.08 | 1.01 | 1.01 | 7 | bench::mark |
| trk_covarep_vq_gci | 1.04 | 1.02 | 1.01 | 7 | bench::mark |
| trk_peakslope | 0.089 | 0.0843 | 0.084 | 7 | bench::mark |
| trk_covarep_creak | 0.476 | 0.45 | 0.448 | 7 | bench::mark |
| trk_covarep_vad_drugman | 0.113 | 0.101 |  0.1 | 7 | bench::mark |
| trk_formant_cgdzp | 0.082 | 0.0765 | 0.0764 | 7 | bench::mark |
| trk_hmpd |  337 |  342 |  342 | 1 | system.time |
| trk_covarep_env_te | 0.697 | 0.688 | 0.672 | 7 | bench::mark |
| trk_covarep_mdq | 0.476 | 0.476 | 0.471 | 7 | bench::mark |
| trk_covarep_gci_se_vq | 0.345 | 0.341 | 0.34 | 7 | bench::mark |

