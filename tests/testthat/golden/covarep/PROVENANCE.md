# MATLAB COVAREP golden fixtures (covarepr wrapper layer)

Reference outputs of MATLAB COVAREP for the superassp wrappers that sit on `covarepr`
(Tasks 3-10 of `planning/2026-12-13-covarepr-migration.md`). They are inputs to
`test-covarepr-wrappers.R` recipe step (b); `test-covarepr-golden.R` checks the provenance.

## Versions

| item | value |
|---|---|
| MATLAB | 25.2.0.2998904 (R2025b), macOS arm64 |
| COVAREP | pinned commit `5a2be5d`; the checkout used (`../covarep` branch `cpp-port`, `6a3dc88ff9135d4aeb4540b7577cebf1df492b5c`) differs from `5a2be5d` only in non-MATLAB files: `git -C ../covarep diff --name-only 5a2be5d 6a3dc88` lists two files under `docs/superpowers/` plus files under `rpkg/` (the covarepr R package skeleton, removed from the MATLAB path by `run_matlab.sh`); no `.m` file outside `rpkg/` differs (verified 2026-12-16) |
| covarepr | `3bcde506c2cf0a83d9c1610dd6a143773905049c` (0.1.0); only its git hash is recorded, nothing is read from it |
| harness | `generate.m` adapts covarepr `tools/matlab/fx_{perfile,hmpd,vq,vad,env_te,creak,pitch_srh,iaif_gci,iaif_ola}.m`; `rnglog/` is covarepr's draw-logging `rand`/`randn` shim, copied verbatim |

## Regenerating and checking

```sh
Rscript tests/testthat/golden/covarep/generate.R --force          # inputs + MATLAB run (about 45 s) + manifests
Rscript tests/testthat/golden/covarep/generate.R --check          # md5 of every .dat and input .wav, source md5s, size < 3.05 MB
Rscript tests/testthat/golden/covarep/generate.R --check --matlab # also re-runs MATLAB into a temp dir; every .dat must be byte-identical
```

`run_matlab.sh` is the same invocation as covarepr's `tools/matlab/run.sh` without writing into `../covarepr`.
Run 2 (`--check --matlab`) reproduced every `.dat` byte for byte. The synthesised `.wav` inputs are produced in base R
(`stats::filter`, `rnorm` with fixed seeds); `--check` compares their md5 and would flag a different platform's rounding.

Layout: `<case>/<name>.dat` (little-endian float64, column-major), `<case>/manifest.json`
(MATLAB version, COVAREP and covarepr commits, source file + md5 + window, `params`, per-step `status`, per-array shape + md5),
`cases/*.wav` (synthesised inputs), `cases.json` (case table consumed by `generate.m`), `matlab_run.log`.
Complex outputs are stored as `<name>_re.dat` / `<name>_im.dat`; `read_golden(case, name)` recombines them.

## Cases

Sample-derived cases read `inst/samples/sustained/*` with the window shown. Window convention (planning ruling, both loader routes):
samples `round(begin*fs)+1 .. round(end*fs)`. The test checks MATLAB's `input_check` against an independent base-R slice of the PCM
and against `.cvp_load_wave()`. `inst/samples/sentences` is empty and every shipped sample is 44.1 kHz, so the other rates are synthesised.

| case | input | rate Hz | bits | ch | window s | samples | role |
|---|---|---|---|---|---|---|---|
| a1_win_44k_16 | sustained/a1.wav | 44100 | 16 | 1 | 1.5-1.75 | 11025 | windowed read, 44.1 kHz |
| a32b_win_44k_32 | sustained/a32b.wav | 44100 | 32 | 1 | 2.0-2.5 | 22050 | 32-bit |
| a64b_win_44k_24 | sustained/a64b.wav | 44100 | 24 | 1 | 2.0-2.5 | 22050 | 24-bit (despite the file name) |
| a1_8k | a1.wav (1.5 s on), windowed-sinc resampled | 8000 | 16 | 1 | whole | 4000 | 8 kHz real speech |
| stereo_22k | a1.wav resampled (ch1) + 0.1*N(0,1) noise (ch2) | 22050 | 16 | 2 | whole | 6615 | stereo, 22.05 kHz |
| vowel_12k | synthetic vowel, f0 110 Hz, formants 700/1200/2600 | 12000 | 24 | 1 | whole | 3600 | untabulated rate |
| noise_16k | 0.1*N(0,1), seed 2 | 16000 | 16 | 1 | whole | 4000 | unvoiced |
| vowel_16k | synthetic vowel, f0 120 Hz (covarepr `syn_vowel` recipe) | 16000 | 16 | 1 | whole | 16000 | 1 s vowel; carries `env_te` and HMPD |
| creak_8k | synthetic irregular, double-pulsed 55 Hz source | 8000 | 16 | 1 | whole | 5600 | creak parity (< 10000 samples) |

The excerpts of a1.wav start at 1.5 s because SRH marks that file voiced only from about 1 s (0-0.5 s: 0 %, 0.5-1 s: 6 %, 1-1.5 s: 62 %, later 100 %).
The 24/32-bit excerpts are 0.5 s (48 GCIs each). To stay under 3 MB, the `light` cases (a1_win_44k_16, a32b, a64b, stereo_22k, vowel_12k, creak_8k) do not store `iaif_ola_g`/`iaif_ola_gd` (the full-resolution `a`, `ag` are stored; `iaif_ola` is exercised in full on vowel_16k, a1_8k and noise_16k; `params.iaif_ola_g_gd` says so in the manifest).
Quirk check: in this run the raw `gci_sedreams` output for `vowel_16k` is strictly increasing (120 GCIs); after the voiced-only filter and `unique` 109 remain. The non-monotonic GCI behaviour of covarepr's forced-F0 cases is not triggered here.

## What each output is (the COVAREP per-file pipeline, SPIKE_NOTES.md)

x = channel 1; `polarity = polarity_reskew(x, fs)`; `x = polarity * x`; SRH `pitch_srh(x, fs, 50, 500, 10)`.

| output | MATLAB call | note |
|---|---|---|
| `polarity` | `polarity_reskew(x, fs)` | +/-1 |
| `srh_F0s`, `srh_VUV`, `srh_SRHVal`, `srh_time` | `pitch_srh(x, fs, 50, 500, 10)` on the polarity-corrected x | `srh_time` in s |
| `gci` | `gci_sedreams(x, fs, F0med, 1)`, `round(*fs)`, drop `<1`/NaN/Inf, drop GCIs where sample-interpolated VUV < 0.5, `unique` | **1-based sample numbers**; `F0med = median(f0(f0>50 & f0<500 & vuv==1))` (in manifest `params`) |
| `gci_raw` | the unfiltered `gci_sedreams` return | seconds |
| `iaif_gci_{g,gd,a,ag}` | `iaif_gci(x, fs, gci/fs, 2*round(fs/2000)+4, 2*round(fs/4000), 0.99, 1)` | `p_vt`, `p_gl` in `params` |
| `iaif_ola_{g,gd,a,ag}` | `iaif_ola(x, fs)` (defaults) | independent of GCIs |
| `vq_{NAQ,QOQ,H1H2,HRF,PSP}` | `get_vq_params(g, gd, fs, gci/fs)` with the `iaif_gci` g, gd | |
| `peakslope` | `peakslope(x, fs)` | |
| `creak_{pp,bin}` | `detect_creaky_voice(x, fs)` on the whole case | exact covarepr parity only below 10000 samples (D7); for the longer cases this is MATLAB's single call, the reference for `segment = FALSE` |
| `vad_{final,mfcc,sadjadi,new,t}` | `VAD_Drugman(x, fs, false)` | |
| `cgdzp_{formants,t}` | `formant_CGDZP(x, fs, 30, 10)` | |
| `env_te_{S_re,S_im,E_re,E_im,cc,n}` | `env_te(S, 30, [], 513, 200, 2, 2)` | **`vowel_16k` only.** cvp_env_te-level fixed input: three 400-sample frames of x starting at samples 1001/2001/3001, multiplied by a symmetric `hann(400)`, 512-point FFT (rows of `S`). The end-to-end MCEP chain is the separate `mcep` row below. `cc` is a 0 x 37 array: MATLAB's `env_te` returns it empty (same in covarepr's own fixture), so `env_te_cc.dat` has 0 bytes |
| `mcep`, `mcep_te` | the MCEP chain of `COVAREP_feature_extraction.m`: `pitch_srh(x, fs, 50, 500, 10)` (F0 0 -> 100) -> `sin_analysis` (`fharmonic`, `use_ls = false`, `dftlen = 4096`, `frames_keepspec`) -> `hspec2spec` -> `env_te` per unique order `round(0.5*fs/f0)` -> `hspec2fwcep(..., fs, 24)` | **all cases** (generate.m step 8b). `mcep` is frames x 25, one frame per SRH time (`srh_F0s` with 0 -> 100 gives the f0 used); `mcep_te` the TE order of each frame. The envelope `E` is not stored (size budget) |
| `hmpd_{f0s,AE,PDM,PDD}`, `hmpd_u`, `hmpd_n` | `hmpd_analysis(x, fs, [], opt)` with `opt = hmpd_analysis()` plus the script's overrides (`usemex=false, amp_enc_method=2, amp_log, pdd_log, pdm_log, amp_order=39, pdd_order=12, pdm_order=24`) | **`vowel_16k` only.** `hmpd_u` = every `rand` draw in call order (column-major) and `hmpd_n` every `randn` draw, logged by `rnglog/rand.m`/`randn.m` - the input of covarepr's replay mechanism (`covarepr:::.hmpd_analysis(..., rand)`); `hmpd_n` is empty (no `randn` draws) |
| `sevq_mdq` | SE-VQ GCIs and MDQ as MATLAB VAT composes them (generate.m step 10) on the **unflipped** signal: `F0mean = median(f0(f0>50 & f0<500 & vuv==1))` of `pitch_srh(x_raw, fs, 50, 500, 10)`; `gci = se_vq(x_raw, fs, F0mean)`; `res = lpcresidual(x_raw, round(.025*fs), round(.005*fs), round(fs/1000)+2)`; `mdq(res, fs, gci)` | M x 2: column 1 the GCI time in s, **zero-based** `(sample-1)/fs` (so the 1-based GCI sample is `round(t*fs)+1`), column 2 the MDQ. `F0mean`, GCI count in `params`. Not run for a32b_win_44k_32 and a64b_win_44k_24 (same recording as a1_win_44k_16; size budget) |
| `sevq_creak_gci` | `se_vq(x_raw, fs, F0mean, creak)` with `creak` = the `detect_creaky_voice` decisions (`creak_bin`) held per sample: decision k over (end of frame k-1, end of frame k] (frame end = `creak_bin(k, 2)`), the last one over the remainder | **`creak_8k` only** (the detector agrees with covarepr only below 10000 samples). Seconds, zero-based. `sevq_creak_n_on` = samples with creak on |
| `input_check` | `[N, sum(x), sum(x.^2), x(1), x(end)]` of the decoded window (before polarity) | lets the R loader be checked against `audioread` |

## Steps that failed, were skipped, or were not run (recorded, not faked)

| case | step | status | reason |
|---|---|---|---|
| noise_16k | gci | failed | `no voiced frames: F0med is NaN` (no voiced frame in white noise; `gci_sedreams` needs an F0) |
| noise_16k | iaif_gci | skipped | fewer than 2 GCIs |
| noise_16k | vq | skipped | no `iaif_gci` output |
| noise_16k | sevq | failed | `no voiced frames: F0mean is NaN` (SE-VQ needs an F0 mean) |
| a32b_win_44k_32, a64b_win_44k_24 | sevq | not run | fixture size budget (same recording as a1_win_44k_16) |
| stereo_22k | creak | failed | MATLAB `detect_creaky_voice` errors "Arrays have incompatible sizes for this operation" at 22.05 kHz; no `creak_*` outputs |
| all except vowel_16k | hmpd | not run | fixture size budget (the recorded draws alone are 150-320 KB per case); `hmpd_analysis` also errors on signals under about 0.75 s ("Data length must be greater than 72 ...") |
| all except vowel_16k | env_te | not run | one fixed input is enough at the `cvp_env_te` level |

`vowel_16k` carries all outputs. Empty-result cases (noise) deliberately have no `gci` file; the tests for Tasks 5-7 assert a warning there.

## Size

Whole tree 3,002,448 bytes (limit 3,050,000, asserted by the test and by `generate.R --check`). The limit was 3,000,000 (tree 2,991,682 bytes before Task B2). Task B2 added the `sevq_mdq`/`sevq_creak_gci` arrays (about 10.6 KB for six cases plus manifest growth), which took the tree to 3,003,902 bytes, past the old limit; it was raised by 50,000 bytes (1.7 %) instead of dropping a fixture, because the new arrays are the only golden for `trk_covarep_mdq` and `trk_covarep_gci_se_vq`. Little headroom is left again: a new fixture has to replace an existing one.

Container exception: `a1_8k/creak_pp` and `vowel_16k/hmpd_f0s` are stored as `.rds` (`xz`, version 2) instead of raw `.dat`. `R CMD check` flags the leading float64 bytes of those two raw files as "executable files" (a content heuristic, not the extension). Their manifest entries carry `"container": "rds"`, and the manifest `md5` is still that of the decoded little-endian float64 bytes, i.e. of MATLAB's original `.dat`, which is unchanged (verified: `identical()` against `git show` of the old files). `generate.R` converts them after the MATLAB run and `--check --matlab` compares decoded values against MATLAB's fresh `.dat`.
