# Mel cepstrum of COVAREP's True Envelope (the MCEP features of COVAREP)

Computes the mel-warped cepstral coefficients of the spectral envelope
exactly as COVAREP's feature-extraction script does
(`COVAREP_feature_extraction.m`), through the covarepr package; it
requires covarepr. The envelope is the True Envelope (`env_te`, an
iterative cepstral smoothing that follows the harmonic peaks) of the
harmonic spectrum around each F0 estimate, so the coefficients describe
the vocal-tract envelope independently of F0. Audio is read at full bit
depth, channel 1, and is not resampled.

## Usage

``` r
trk_covarep_env_te(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  minF = 50,
  maxF = 500,
  windowShift = 10,
  mcep_order = 24,
  toFile = FALSE,
  explicitExt = "ete",
  outputDirectory = NULL,
  verbose = TRUE
)
```

## Arguments

- listOfFiles:

  Character vector of audio file paths. Any format supported by av is
  accepted; non-native inputs are transcoded automatically.

- beginTime:

  Start time for the extracted portion in seconds. Default: NULL
  (beginning of signal). Note: uses `beginTime`/`endTime` (seconds)
  matching DSP function conventions, unlike
  [`read_audio()`](https://humlab-speech.github.io/superassp/reference/read_audio.md)
  which uses `begin`/`end`.

- endTime:

  The end time of the section of the sound files that should be analysed
  (in seconds). Use 0 for end of file.

- minF, maxF:

  Numeric. F0 search range of the SRH estimate in Hz. Defaults 50 and
  500 (COVAREP's script values).

- windowShift:

  Numeric. Frame shift (hop of the SRH F0 track) in milliseconds; sets
  the output frame rate (1000 / windowShift Hz). Default 10 ms.

- mcep_order:

  Integer. Order of the mel cepstrum; the track has `mcep_order + 1`
  columns (c0 ... c_order). Default 24 (COVAREP's `MCEP_ord`).

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the number
  written invisibly. If `FALSE`, return an `AsspDataObj`. Default
  `FALSE`.

- explicitExt:

  Character. Output file extension. Default `"ete"`.

- outputDirectory:

  The directory where the slice file should be stored. If not defiled
  (NULL), the sparse slice file will placed in the same folder as the
  media file.

- verbose:

  Logical. Show a progress bar (sequential path) or a progress-aware
  parallel apply (`pbapply`/`pbmcapply`, if installed).

## Value

If `toFile = FALSE`: an `AsspDataObj` with one track:

- `mcep`:

  REAL64, mel cepstrum of the True Envelope, n_frames x (mcep_order +
  1).

Frame rate: `1000 / windowShift` Hz (100 Hz at the default). The first
frame is at `beginTime` plus the first SRH time (`start_time`). The
object carries the sample rate of the audio file as `origFreq`. If
`toFile = TRUE`: the number of files written, invisibly. A file that
fails (for example a signal shorter than the SRH analysis needs, or a
digitally silent one) gives a warning and `NULL` (`FALSE` when writing);
the batch continues.

## Details

The chain is COVAREP's own, with COVAREP's constants:

1.  polarity correction
    ([`covarepr::cvp_polarity_reskew()`](https://humlab-speech.github.io/covarepr/reference/cvp_polarity_reskew.html)),
    the signal is multiplied by the detected polarity;

2.  F0 by SRH
    ([`covarepr::cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.html),
    `minF`-`maxF`, hop `windowShift` ms); unvoiced frames (F0 = 0) are
    given F0 = 100 Hz, as in the script, so every SRH frame yields one
    analysis frame;

3.  sinusoidal analysis at the SRH times
    ([`covarepr::cvp_sin_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin_analysis.html):
    harmonic model, peak picking, 4096-point DFT, spectra kept);

4.  [`covarepr::cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.html):
    `hspec2spec`, then `env_te` of order `round(0.5 * fs / F0)` per
    frame, then `hspec2fwcep` of the conjugated envelope (mel warping at
    the sample rate of the file).

The result matches MATLAB COVAREP (R2025b) in the committed golden
fixtures; see `tests/testthat/golden/covarep`. A frame in an unvoiced
stretch carries the envelope of a 100 Hz harmonic model and is not a
meaningful voice feature; combine with
[`trk_pitch_srh`](https://humlab-speech.github.io/superassp/reference/trk_pitch_srh.md)
voicing if that matters. The envelope itself
(`covarepr::cvp_mcep_te()$E`) is not returned.

## Examples

``` r
if (FALSE) { # \dontrun{
trk_covarep_env_te(
  system.file("samples", "sustained", "a1.wav", package = "superassp"),
  toFile = FALSE
)
} # }
```
