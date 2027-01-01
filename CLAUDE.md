# CLAUDE.md

**superassp**: R package for speech signal processing. Self-contained
(no wrassp required). Unified interface via SSFF/AsspDataObj. Outputs
compatible with emuR.

## Design Priorities (in order)

1.  **Faithfulness** — DSP output must match the original/reference
    procedure. This is the top priority.
2.  **Efficiency** — pursue speed only where it does **not** change
    results.

When the two conflict, faithfulness wins. Concretely: SIMD/vectorized
kernels are written in **double precision** so their output matches the
scalar reference within rounding (see SIMD below); never trade numeric
fidelity for throughput without an explicit decision.

## Quick Reference

``` r

# DEV WORKFLOW
devtools::load_all()              # Load for development
Rcpp::compileAttributes()         # After C++ changes
devtools::document()              # Regen docs
devtools::test()                  # Run tests
devtools::check()                 # Full check

# BEFORE COMMITTING
devtools::document()
devtools::test()

# VENDORED UPSTREAM LIBRARIES
# src/SPTK, src/ESTK, src/tcl-snack, src/Yin-Pitch-Tracking, src/pyin and
# src/tandem are committed as plain files — no `git submodule` step exists.
# Pinned upstream revisions: inst/VENDORED_SOURCES.md
```

## Adding DSP Functions

### C++ (preferred for speed)

1.  Implement `src/myfunction.cpp` with `// [[Rcpp::export]]`. Mark
    internal Rcpp bindings `@keywords internal` + `@noRd` — never
    `@export`.
2.  [`Rcpp::compileAttributes()`](https://rdrr.io/pkg/Rcpp/man/compileAttributes.html)
3.  Create R wrapper `R/ssff_cpp_<origin>_<algo>.R` (origin = `sptk`,
    `estk`, `snack`, `covarep`, …)
4.  Wrapper obtains audio via
    `assp_load_audio_for_dsp(file, begin, end, framework = "sptk")` (or
    appropriate framework)
5.  `devtools::document()`; add tests `tests/testthat/test-<algo>.R`

### ASSP Library (C)

Use unified
[`processMediaFiles_LoadAndProcess()`](https://humlab-speech.github.io/superassp/reference/processMediaFiles_LoadAndProcess.md)
helper:

``` r

result <- processMediaFiles_LoadAndProcess(
  listOfFiles, beginTime, endTime,
  nativeFiletypes = c("wav", "au"),
  fname = "assp_function_name",
  toFile, verbose, param1 = ...,
  explicitExt, outputDirectory
)
```

### pladdrr (Praat from R)

1.  Create R wrapper `R/ssff_pladdrr_<algo>.R` (or
    `R/list_pladdrr_<algo>.R` for summary outputs)
2.  Wrapper obtains a pladdrr `Sound` via
    `assp_load_audio_for_dsp(file, begin, end, framework = "pladdrr")`
    (which delegates to
    [`av_load_for_pladdrr()`](https://humlab-speech.github.io/superassp/reference/av_load_for_pladdrr.md)
    and handles av-fallback transcoding)
3.  Convert pladdrr output to AsspDataObj for `trk_*` or to a list for
    `lst_*`

### Summary Functions (`lst_*`)

If writing JSTF (JSON Track Format) files:

``` r

lst_function <- function(listOfFiles, ..., toFile = FALSE,
                         explicitExt = "ext", outputDirectory = NULL) {
  results <- your_processing()
  if (toFile) {
    json_obj <- create_json_track_obj(results, ...)
    write_jstf(json_obj, output_path)
    return(invisible(output_path))
  }
  return(results)
}
attr(lst_function, "ext") <- "ext"
attr(lst_function, "outputType") <- "JSTF"
```

## Function Naming & Requirements

**Allowed user-exported prefixes**: - `trk_*` — Time-series tracks
(signal following audio, e.g., F0, formants, energy) - `lst_*` — Summary
statistics (scalars/vectors, e.g., jitter, voice quality measures) -
`ucnv_*` — Unit conversions (Hz↔︎Bark/Mel/ERB/semitone, dB↔︎phon/sone) -
`read_*` / `write_*` — I/O for SSFF, JSTF, audio

Within `trk_*`, names follow `trk_<metric>_<algorithm>` where the metric
is non-obvious from the algorithm name. Examples: - `trk_pitch_rapt`,
`trk_pitch_swipe`, `trk_pitch_ac`, `trk_pitch_cc`, … — pitch trackers -
`trk_pitchmark_estk`, `trk_pitchmark_reaper` — pitch-mark detectors -
`trk_formant_burg`, `trk_formant_forest`, `trk_formant_snack`,
`trk_formant_cgdzp`, `trk_formant_tvwlp` — formant trackers - `trk_rms`,
`trk_acf`, `trk_zcr`, `trk_lpc`, … — single-metric analyses (no `_ana`
suffix) - `trk_dft_spectrum`, `trk_lps_spectrum`, `trk_css_spectrum` —
spectra (snake_case, never camelCase)

**Required for all `trk_*` functions**: - Parameter: `toFile` (default
FALSE), `explicitExt`, `outputDirectory` - Attributes: `ext`, `tracks`,
`outputType` (“SSFF”), `nativeFiletypes` - Logic: Write SSFF if
`toFile=TRUE`, return AsspDataObj if `FALSE`

**Standard parameters** (if applicable): - `listOfFiles` — Input
path(s) - `beginTime`, `endTime` — Time windowing (seconds) -
`windowShift` — Frame shift (ms) - `minF`, `maxF` — Pitch range -
`verbose` — Progress messages

## File Organization

R-source filenames follow
`<output_kind>_<implementation_origin>_<algorithm>.R`.

- **output_kind**: `ssff` (time-series track), `list` (summary), `read`,
  `write`, `ucnv`, `helpers`
- **implementation_origin**: `c_assp`, `cpp`, `cpp_sptk`, `cpp_estk`,
  `cpp_snack`, `cpp_covarep` (thin wrapper over the covarepr package, no
  C++ here), `cpp_opensmile`, `pladdrr`, `r` (pure R)

Examples: - `R/ssff_c_assp_rmsana.R` — libassp C, RMS analyser -
`R/ssff_cpp_sptk_rapt.R` — SPTK C++, RAPT pitch -
`R/ssff_cpp_covarep_iaif.R` — covarepr-backed COVAREP wrapper, IAIF (see
COVAREP via covarepr) - `R/ssff_cpp_estk_pda.R` — ESTk C++, PDA -
`R/ssff_pladdrr_pitch.R` — pladdrr (Praat) pitch -
`R/list_pladdrr_avqi.R` — pladdrr AVQI summary -
`R/list_cpp_opensmile_eGeMAPS.R` — openSMILE C++ feature set -
`R/list_r_polarity.R`, `R/list_r_voxit.R`, `R/list_r_vowel_space.R` —
summary measures (`lst_voxit` via `voxitr`; the others pure R) -
`R/helpers_dysprosody_*.R` — internal helpers for the dysprosody
pipeline

Class / format infrastructure: - `R/assp_dataobj*.R`,
`R/assp_generics.R`, `R/assp_dataobj_methods.R` — AsspDataObj class + S3
generics - `R/jstf_*.R` — JSTF format infrastructure (`read_jstf`,
`write_jstf`, validators) - `R/s7_avaudio.R`, `R/s7_methods.R` —
internal S7 AVAudio dispatch - `R/read_audio.R`, `R/read_ssff.R`,
`R/write_ssff.R` — public I/O - `R/audio_loader.R` —
`assp_load_audio_for_dsp()` uniform helper for DSP wrappers -
`R/av_helpers.R`, `R/pladdrr_helpers.R`, `R/sptk_helpers.R`,
`R/helpers_av_sptk.R`, `R/wav_helpers.R`, `R/prep_recode.R`,
`R/cache_media_info.R` — internal media plumbing - `R/error_helpers.R` —
user-facing error/warning formatters (the reporting standard) -
`R/assp_types.R`, `R/assp_checks.R`, `R/assp_library_vars.R`,
`R/constants.R`, `R/validation_helpers.R` — type/validation/config
internals - `R/track_helpers.R`, `R/track_attribute_helpers.R`,
`R/track_labels_plotmath.R`, `R/trackdata_extensions.R`, `R/ggtrack.R`,
`R/ggtrack_geoms.R` — track data-layer helpers + emuR/plotting glue -
`R/vat_internal_*.R` — internal Voice Analysis Toolkit (Kane’s MATLAB
VAT) pipeline. Kept: creak, dsp, iaif, lf, lpc, pitch, se_vq,
voice_quality (behind `trk_creak_vat`, `trk_iaif_vat`, `trk_pitch_vat`,
`lst_vq_vat`, `lst_lf_vat_synthesis`). Removed in 3.4.0 (replaced by
covarepr wrappers): `trk_gci_vat`, `trk_mdq_vat`, `trk_peakslope_vat`
and their internals; see NEWS for the old-to-new table and
`planning/2026-12-30-vat-equivalence.md` for the measurements -
`R/sister_helpers.R` — guards and exact audio loader for `voxitr`,
`rsacc` and `worldr` - `R/ssff_cpp_sacc.R` — SAcC pitch wrapper via
`rsacc` - `R/onnxruntime.R` — ONNX runtime integration -
`src/simd_utils.hpp` — reusable double-precision SIMD primitives (see
Implementation Focus → SIMD)

Bundled C/C++ libraries (do not modify directly): - `src/assp/`,
`src/SPTK/`, `src/ESTK/`, `src/tcl-snack/` (vendored upstream — see
`inst/VENDORED_SOURCES.md`) - `src/opensmile/` — OpenSMILE C++ (bundled,
editable) - `src/Makevars` — Compilation config (CRITICAL—include paths
and source lists) - `tests/testthat/test-*.R` — Tests

## Architecture: Three-Layer DSP

**Layer 1: Core implementations** - C/C++: ASSP (`src/assp/`), ESTk
(`src/ESTK/`), SPTK (`src/SPTK/`), OpenSMILE (`src/opensmile/`), COVAREP
via the `covarepr` package (Suggests; wrappers abort with an install
hint when it is missing) - pladdrr (Praat from R) for Praat-native
algorithms

**Layer 2: Low-level Rcpp bindings (`*_cpp` functions)** - Direct C++
bindings: `rapt_cpp()`, `swipe_cpp()`, `reaper_cpp()`,
`estk_pitchmark_cpp()`, … - Require AsspDataObj input - Exposed in
`R/RcppExports.R` (auto-generated) - **Always internal** — never
`@export`. Mark with `@keywords internal` + `@noRd` in the C++ roxygen
header.

**Layer 3: High-level wrappers** (user-facing) -
[`trk_pitch_rapt()`](https://humlab-speech.github.io/superassp/reference/trk_pitch_rapt.md),
[`trk_pitch_swipe()`](https://humlab-speech.github.io/superassp/reference/trk_pitch_swipe.md),
[`trk_pitch_reaper()`](https://humlab-speech.github.io/superassp/reference/trk_pitch_reaper.md),
[`trk_rms()`](https://humlab-speech.github.io/superassp/reference/trk_rms.md),
… etc. - Obtain audio via `assp_load_audio_for_dsp()` (uniform fallback
contract) - Auto-parallelize for 2+ files - Support `toFile=TRUE/FALSE`

## Media Processing

**Audio-loading contract** (every DSP wrapper): 1. Try the framework’s
native loader (libassp via
[`processMediaFiles_LoadAndProcess()`](https://humlab-speech.github.io/superassp/reference/processMediaFiles_LoadAndProcess.md),
pladdrr via
[`av_load_for_pladdrr()`](https://humlab-speech.github.io/superassp/reference/av_load_for_pladdrr.md),
etc.) 2. On failure / unsupported format, fall back to
[`read_audio()`](https://humlab-speech.github.io/superassp/reference/read_audio.md)
(which itself does libassp-then-`av`) 3. If the framework can’t consume
an AsspDataObj, dump to a temp WAV via
[`avaudio_to_tempfile()`](https://humlab-speech.github.io/superassp/reference/avaudio_to_tempfile.md)
and pass the path

`assp_load_audio_for_dsp(file, begin, end, samples, framework)` (in
`R/audio_loader.R`) wraps this contract — call it from new wrappers.

**Public reader**:
`read_audio(fname, begin = 0, end = 0, samples = FALSE)` — single
user-facing audio loader. Mirrors
[`wrassp::read.AsspDataObj`](https://rdrr.io/pkg/wrassp/man/read.AsspDataObj.html).
Sample-accurate windowing for variable-rate containers via
[`av::av_media_info()`](https://docs.ropensci.org/av/reference/info.html).

**Key internal helpers** (all `@keywords internal`): - `R/av_helpers.R`
—
[`av_to_asspDataObj()`](https://humlab-speech.github.io/superassp/reference/av_to_asspDataObj.md),
[`processMediaFiles_LoadAndProcess()`](https://humlab-speech.github.io/superassp/reference/processMediaFiles_LoadAndProcess.md) -
`R/pladdrr_helpers.R` —
[`av_load_for_pladdrr()`](https://humlab-speech.github.io/superassp/reference/av_load_for_pladdrr.md) -
`R/s7_avaudio.R` —
[`read_avaudio()`](https://humlab-speech.github.io/superassp/reference/read_avaudio.md),
[`as_avaudio()`](https://humlab-speech.github.io/superassp/reference/as_avaudio.md),
[`avaudio_to_tempfile()`](https://humlab-speech.github.io/superassp/reference/avaudio_to_tempfile.md)
(S7 internal dispatch) - `R/prep_recode.R` —
[`prep_recode()`](https://humlab-speech.github.io/superassp/reference/prep_recode.md)
(in-memory transcoding)

**S7 AVAudio class** (internal): used for memory-only dispatch in
`s7_methods.R`. The class constructor and helpers are NOT exported;
users obtain audio data only via
[`read_audio()`](https://humlab-speech.github.io/superassp/reference/read_audio.md)
returning an AsspDataObj.

**Lossy-input warning** (design goal): applying a DSP routine to a
lossy-encoded signal presents a warning. Two paths cover this: - **Batch
libassp wrappers** —
[`processMediaFiles_LoadAndProcess()`](https://humlab-speech.github.io/superassp/reference/processMediaFiles_LoadAndProcess.md)
(`R/av_helpers.R`) warns on non-lossless input (gated by `verbose`). -
**Single-file / newer wrappers** — `assp_load_audio_for_dsp()` calls
`.warn_if_lossy_input()` (`R/audio_loader.R`), which checks the
extension against
[`knownLossless()`](https://humlab-speech.github.io/superassp/reference/knownLossless.md)
(`R/assp_types.R`) and emits `cli::cli_warn(...)` **once per file per
session** (via `.frequency`/`.frequency_id`). New wrappers that route
audio through `assp_load_audio_for_dsp()` get this for free.

The warning lives in the DSP-loading helper, **not** in
[`read_audio()`](https://humlab-speech.github.io/superassp/reference/read_audio.md)
— raw I/O may be called on lossy audio intentionally. Lossless set: wav,
flac, aiff, wv, ape, tta, caf, au, w64, dsf, dff, kay, nist, nsp.
Anything else (mp3, aac, ogg/vorbis, opus, wma, m4a, …) is treated as
lossy.

**Error/warning reporting**: use
[`cli::cli_warn`](https://cli.r-lib.org/reference/cli_abort.html)/[`cli::cli_abort`](https://cli.r-lib.org/reference/cli_abort.html)
or the formatters in `R/error_helpers.R` (`format_processing_error`,
`format_processing_warning`, `format_validation_error`,
`safe_error_message`) — not bare
[`warning()`](https://rdrr.io/r/base/warning.html)/[`stop()`](https://rdrr.io/r/base/stop.html)
— so user-facing messages (including data-loss notices) are consistent
(design goal: robust reporting).

## COVAREP via covarepr

COVAREP is **not bundled**. The algorithms live in the `covarepr`
package (GitHub `humlab-speech/covarepr`, Suggests, `>= 0.3.0`);
superassp holds thin wrappers that load audio at full resolution
(`.cvp_load_wave()`), window, plumb polarity/GCIs, call
`covarepr::cvp_*` through `.cvp_call()` (install hint, `cli`
warnings/errors) and emit SSFF/JSTF. Shared plumbing:
`R/covarepr_helpers.R`. Wrappers (all call `.require_covarepr()`;
`tests/testthat/test-covarepr-missing.R` checks the abort for each):

- `R/ssff_cpp_covarep_creak.R` (`trk_covarep_creak`), `_env_te.R`
  (`trk_covarep_env_te`), `_formant_cgdzp.R` (`trk_formant_cgdzp`),
  `_gci_se_vq.R` (`trk_covarep_gci_se_vq`), `_hmpd.R` (`trk_hmpd`),
  `_iaif.R` (`trk_covarep_iaif`), `_mdq.R` (`trk_covarep_mdq`),
  `_peakslope.R` (`trk_peakslope`), `_vad_drugman.R`
  (`trk_covarep_vad_drugman`), `_vq_gci.R` (`trk_covarep_vq_gci`)
- `R/ssff_cpp_srh.R` (`trk_pitch_srh`), `R/list_cpp_covarep_gci.R`
  (`lst_covarep_gci_sedreams`), `R/ssff_cpp_covarep_vq.R`
  (`lst_covarep_vq`), `R/list_r_polarity.R` (`lst_polarity`)
- Not covarepr-backed: `R/ssff_cpp_covarep_gfmiaif.R` (`trk_gfmiaif`;
  Perrotin and McLoughlin 2019, Python-derived, outside covarepr’s
  scope).

**Test diet (D12).** superassp keeps MATLAB COVAREP goldens
(`tests/testthat/golden/covarep/`, provenance in its `PROVENANCE.md`)
for the **wrapper layer only**: loader window, polarity, `gci / fs`,
units, output shape. They are the only end-to-end evidence for those
steps (they found the loader off-by-one). Algorithm-level parity
(covarepr vs MATLAB) is owned and tested by covarepr; do not add
algorithm-parity tests here. The golden tree is capped at 3,050,000
bytes (asserted by `test-covarepr-golden.R` and `generate.R --check`);
two arrays are stored as `.rds` because R CMD check flags their raw
bytes as executables.

**Test gating.** Tests that call covarepr use
`skip_if_not_installed("covarepr")`. Tight MATLAB bounds apply only
where `.cvp_exact_platform()` (`tests/testthat/helper-covarepr-exact.R`)
is TRUE: macOS arm64, a covarepr whose FFT backend is FFTW, and the
`CVP_EXACT` setting: when `CVP_EXACT` is unset the result is
`interactive() || NOT_CRAN=true`; `CVP_EXACT=1` alone gives TRUE once
platform and backend hold; `CVP_EXACT=0` (or any other value) forces
FALSE. `CVP_EXACT=1` cannot force exactness where the platform or
backend conditions fail. Elsewhere (Linux/Windows with fdlibm twiddles:
not measured here; covarepr 0.2.x pocketfft builds are below the
minimum) the default tolerances and the documented known misses apply
(for example H1H2 on `a1_win_44k_16`).

**CI.** `.github/workflows/R-CMD-check.yaml`, `test-coverage.yaml` and
`pkgdown.yaml` install `github::humlab-speech/covarepr`, so CI runs the
covarepr-backed tests on the non-exact path. Without covarepr installed
only the missing-covarepr tests and structural tests run. `DESCRIPTION`
has `covarepr (>= 0.3.0)` and `Remotes: humlab-speech/covarepr`; the
package relicenses to GPL (\>= 3) when covarepr moves to Imports.

## Plotting (ggplot2)

`ggplot2` is a **suggested** dependency. The plotting surface is
`R/ggtrack_geoms.R` (layers + data prep,
[`geom_track()`](https://humlab-speech.github.io/superassp/reference/geom_track.md),
[`geom_spectrogram()`](https://humlab-speech.github.io/superassp/reference/geom_spectrogram.md))
and `R/ggtrack.R` (axis labels,
[`ggtrack()`](https://humlab-speech.github.io/superassp/reference/ggtrack.md));
both guard on
[`requireNamespace("ggplot2")`](https://ggplot2.tidyverse.org) and abort
with an install hint. Label helpers
[`get_track_label()`](https://humlab-speech.github.io/superassp/reference/get_track_label.md)/[`get_track_label_expr()`](https://humlab-speech.github.io/superassp/reference/get_track_label_expr.md)
live with the classes (`R/assp_dataobj.R`, `R/track_labels_plotmath.R`).

- The layers accept an `AsspDataObj`, the wide table from
  [`as.data.frame.AsspDataObj()`](https://humlab-speech.github.io/superassp/reference/AsspDataObj.md),
  or an already long table.
- ggplot2 ≥ 4.0 hands a layer only its **evaluated aesthetics**, so
  `setup_data()` cannot see the tracks. Data is therefore rewritten
  before `layer()` is built, and when the data is inherited the layer
  gets a data *function* (`layer(data = function(plot_data) ...)`),
  which ggplot2 applies to the plot data at build time.
- The rewrite produces a long table: `frame_time`, `value`, `track`
  (cleaned column name, e.g. `F1_Hz`), `band` (track template,
  e.g. `Fi[Hz]`), `bin` (coefficient index, `NA` for single-column
  tracks) — plus `freq` for spectrograms. Mappings refer to that table,
  hence `inherit.aes = FALSE`.
- Spectra: SSFF stores coefficients from 0 Hz to the Nyquist rate, so
  `bin_hz = origFreq / (2 * (n - 1))`. Verified against
  [`trk_dft_spectrum()`](https://humlab-speech.github.io/superassp/reference/trk_dft_spectrum.md),
  [`trk_lps_spectrum()`](https://humlab-speech.github.io/superassp/reference/trk_lps_spectrum.md)
  and
  [`trk_css_spectrum()`](https://humlab-speech.github.io/superassp/reference/trk_css_spectrum.md)
  on a 1 kHz tone (peak at bin 47 of 1025 ≈ 990 Hz); the
  `origFreq / ncol` recipe that used to sit in the CSS/LPS examples was
  twice the true spacing.
- `fortify.AsspDataObj`/`fortify.JsonTrackObj` are registered in
  `.onLoad` (`R/zzz.R`) because the generic lives in a suggested
  package. The fortified table is plain numeric: unit-assigned columns
  are `units` objects, which need the units package attached before
  ggplot2 can scale them.
- `GeomTrack`/`GeomSpectrogram` are created per layer by
  `.assp_geom(name, parent)`, since ggplot2 may be absent when the
  package loads.

## plabench Integration (June 2026)

Selected pladdrr-based voice analysis functions (`trk_praatsauce`,
`lst_pharyngeal`, `lst_voice_tremor`) now include bug fixes from
plabench (companion project with R re-implementations of Praat
algorithms). Fixes integrated:

- **praatsauce**: Unvoiced F0 frames now 0 (not NaN); spectral guard
  adds `!= 0` check alongside `!is.nan()`
- **pharyngeal**: Window sizes pitch-independent (onset 40ms fixed, mid
  ±20ms fixed); onset spectral window anchored on intensity max (not
  interval start); UNDEFINED sentinel → NaN
- **tremor**: Pitch intensity extraction moved before FCoM gate (ensures
  FCoM computed even when ftrf=0)
- **intensity**: Energy-domain mean computed explicitly
  (10\*log10(mean(10^(frames/10)))) for Praat-exact behavior

These changes align superassp’s pladdrr backends with fixed behavior in
plabench. No API changes; frame-level output may differ (unvoiced f0 is
now 0, not NaN in praatsauce — user code checking `is.nan(f0)` may need
updating to `f0 == 0`).

## Dependencies

**Required** (Imports): - av, Rcpp, S7, parallel, cli, rlang - tidyr,
assertthat, readr, stringr, tools, digest, logger, uuid, R.matlab,
dplyr, purrr - pladdrr (for Praat-backed algorithms)

**System**: C++11 compiler (gcc, clang, MSVC)

**Bundled**: - ASSP C library (`src/assp/`) - SPTK (`src/SPTK/`,
vendored) - ESTk (`src/ESTK/`, vendored) - OpenSMILE C++
(`src/opensmile/`, editable) - COVAREP: no longer bundled C++. Provided
by the `covarepr` package (Suggests, `>= 0.3.0`, enforced by
`.require_covarepr()`; 0.3.0 is the first release with the exact
FFTW/fdlibm numerics, bit-exact against MATLAB on Apple arm64; install
from `github::humlab-speech/covarepr`). The
`trk_covarep_*`/`lst_covarep_*`/`trk_peakslope`/`trk_formant_cgdzp`/`trk_hmpd`/`lst_polarity`/`trk_pitch_srh`
wrappers call `.require_covarepr()`. The package relicenses to GPL (\>=
3) when covarepr moves to Imports (not yet).

## Testing Patterns

``` r

test_that("function works with single file", {
  skip_if_not_installed("superassp")
  test_wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(test_wav == "", "Test file not found")
  result <- my_function(test_wav, toFile = FALSE, verbose = FALSE)
  expect_s3_class(result, "AsspDataObj")
  expect_true("track_name" %in% names(result))
})
```

### SSFF read/write regression tests (`wrassp` as the reference)

- `tests/testthat/golden/ssff/` holds SSFF fixtures produced by
  **wrassp** (the package the ASSP reader/writer came from) plus the
  object
  [`wrassp::read.AsspDataObj()`](https://rdrr.io/pkg/wrassp/man/read.AsspDataObj.html)
  returned for each one (`.expected.rds`). `PROVENANCE.md` records
  versions, input md5s and per-fixture md5s; `generate.R` regenerates
  the set (`--check` verifies byte-stability, and
  `test-ssff-wrassp-golden.R` re-checks every md5). These tests need no
  wrassp.
- `test-ssff-wrassp-interop.R` re-runs the comparison against the
  *installed* wrassp through `helper-wrassp-interop.R` +
  `scripts/wrassp_interop.R`. It runs wrassp in a subprocess on purpose:
  loading wrassp into the test session registers its
  [`print()`](https://rdrr.io/r/base/print.html)/`as_tibble()` methods
  for `AsspDataObj` over ours and would make dispatch depend on test
  order. Absent wrassp → skipped; broken interop run → hard failure.
- The reader must keep agreeing with
  [`wrassp::read.AsspDataObj()`](https://rdrr.io/pkg/wrassp/man/read.AsspDataObj.html)
  for full and windowed reads, and
  [`write_ssff()`](https://humlab-speech.github.io/superassp/reference/write_ssff.md)
  must stay byte-identical to
  [`wrassp::write.AsspDataObj()`](https://rdrr.io/pkg/wrassp/man/write.AsspDataObj.html)
  for NA-free objects. The two intended divergences —
  [`read_track()`](https://humlab-speech.github.io/superassp/reference/read_track.md)
  mapping stored `0` to `NA`, and the writer storing `NA`/`NaN` as `0` —
  are pinned by their own assertions; do not “fix” either by relaxing a
  test.
- New SSFF reader/writer behaviour needs a fixture-level assertion, not
  only a synthetic one: extend `generate.R` when a new *shape* appears
  (multi-field spectra, many-track, integer tracks, big-endian
  derivatives) and regenerate with `--force`.

## Troubleshooting

**C++ compilation**: `undefined reference to SPTK::...`

``` bash
devtools::clean_dll()
devtools::load_all()
```

**Function not exported**: Add `@export` to roxygen2 comment (only for
`trk_*`, `lst_*`, `ucnv_*`, `read_*`, `write_*` per Export Policy
below), then `devtools::document()`

**av::read_audio_bin fails**: Check av package installed + FFmpeg
available
([`av::av_video_info()`](https://docs.ropensci.org/av/reference/info.html))

**Tests timeout**: Disable parallel:
`trk_pitch_rapt(..., parallel = FALSE)`

## Export Policy (strict)

User-exportable **only**: - `trk_*`, `lst_*` — DSP functions - `ucnv_*`
— Unit conversion - `read_*`, `write_*` — I/O (`read_ssff`,
`read_audio`, `read_jstf`, `read_track`, `write_ssff`, `write_jstf`,
`write_track`) - `geom_*` — ggplot2 layers for the package’s data
objects (`geom_track`, `geom_spectrogram`), plus the label helpers they
pair with (`ggtrack`, `get_track_label`, `get_track_label_expr`) - S3
generics on data classes: `sample_rate`, `n_records`, `signal_duration`,
`start_time`, `track_names`, `file_path`, `track_formats` (deprecated
aliases still exported for 2.8.x compat: `rate`, `numRecs`, `dur`,
`startTime`, `tracks`)

**Not exported** (internal — use
[`inherits()`](https://rdrr.io/r/base/class.html), internal access via
`:::` for tests): - Class constructors (`AVAudio`) - Type predicates
(`is.AsspDataObj`) - All `*_cpp` Rcpp bindings - All audio-loader
helpers (`av_to_asspDataObj`, `read_avaudio`, `prep_recode`, …) - All
format-helper / track-helper / validation utilities

The export-policy unit test (`tests/testthat/test-export-policy.R`)
enforces this surface — it greps `getNamespaceExports("superassp")`
against the allowed regex.

Class conversion/print methods (`print`, `summary`, `as.data.frame`,
`as_tibble`, `cut`) are documented **with the class** via `@describeIn`.
The 7 accessor generics (`sample_rate`, `n_records`, `signal_duration`,
`start_time`, `track_names`, `file_path`, `track_formats`) and 5
deprecated aliases (`rate`, `numRecs`, `dur`, `startTime`, `tracks`) are
all documented together on the standalone `assp_accessors` page via
`@rdname assp_accessors`.

## Critical Files (DO NOT EDIT DIRECTLY)

Auto-generated (regenerate instead): - `R/RcppExports.R` — Generated by
[`Rcpp::compileAttributes()`](https://rdrr.io/pkg/Rcpp/man/compileAttributes.html) -
`src/RcppExports.cpp` — Generated by
[`Rcpp::compileAttributes()`](https://rdrr.io/pkg/Rcpp/man/compileAttributes.html) -
`NAMESPACE` — Generated by `devtools::document()` - `man/*.Rd` —
Generated from roxygen2 comments

Vendored upstream code (patch the fork, then re-vendor — see
`inst/VENDORED_SOURCES.md`): - `src/SPTK/`, `src/ESTK/`,
`src/tcl-snack/`, `src/Yin-Pitch-Tracking/`, `src/pyin/`, `src/tandem/`

Configuration (edit carefully): - `src/Makevars` — Compilation config
(critical) - `inst/VENDORED_SOURCES.md` — vendored upstream revisions -
`DESCRIPTION` — Package metadata

## Implementation Focus

**Prioritize C++ over Python** (2-3x faster). Use Python only for
specialized algorithms (deep learning, Praat integration). **Always use
[`av::read_audio_bin()`](https://docs.ropensci.org/av/reference/read_audio.html)
for audio loading**, not librosa. Test with multiple media formats (WAV,
MP3, MP4). **Regenerate docs before committing**:
`devtools::document()` + `devtools::test()`.

### SIMD (xsimd / RcppXsimd)

RcppXsimd is a dependency (`DESCRIPTION` LinkingTo;
`-DRCPPXSIMD_AVAILABLE` in `src/Makevars`). Vectorize hot numeric loops
(dot products, energy sums, FIR/convolution, autocorrelation) using the
guarded pattern — **never** unconditionally, always with a scalar
fallback:

``` cpp
#ifdef RCPPXSIMD_AVAILABLE
  using batch_type = xsimd::simd_type<double>;   // double: faithful to scalar (goal #1)
  // ... xsimd batches + xsimd::hadd reduction + scalar tail ...
#else
  // plain scalar loop
#endif
```

- **Reusable primitives**: `src/simd_utils.hpp` — `sasp::simd_dot`,
  `sasp::simd_energy`, `sasp::simd_fir` (header-only, double precision).
  Prefer these over hand-rolling.
- **Precision rule**: use `xsimd::batch<double>` unless the scalar
  reference was already `float` (e.g. `src/yin_wrapper.cpp`). Double
  keeps SIMD output equal to scalar within testthat’s default
  `expect_equal` tolerance.
- **No architecture flags**: do **not** add `-march=native` / `-mavx*`
  to `src/Makevars` — it is non-reproducible and CRAN-hostile. xsimd
  uses the compiler’s baseline ISA (SSE2/NEON), which is portable and
  already how the existing SIMD kernels build.
- Canonical examples: `src/yin_wrapper.cpp` (float reference) and
  `src/simd_utils.hpp` primitives (`src/simd_exports.cpp` binds them for
  tests).
- Faithfulness is guarded by `tests/testthat/test-simd.R` (SIMD vs
  base-R reference).

## graphify

This project has a graphify knowledge graph at graphify-out/.

Rules: - Before answering architecture or codebase questions, read
graphify-out/GRAPH_REPORT.md for god nodes and community structure - If
graphify-out/wiki/index.md exists, navigate it instead of reading raw
files - For cross-module “how does X relate to Y” questions, prefer
`graphify query "<question>"`, `graphify path "<A>" "<B>"`, or
`graphify explain "<concept>"` over grep — these traverse the graph’s
EXTRACTED + INFERRED edges instead of scanning files - After modifying
code files in this session, run `graphify update .` to keep the graph
current (AST-only, no API cost)
