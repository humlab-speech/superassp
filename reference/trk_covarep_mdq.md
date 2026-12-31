# Maxima Dispersion Quotient (MDQ) through covarepr

Computes the Maxima Dispersion Quotient of Kane and Gobl (2013), a
measure of how impulse-like the glottal excitation is (higher values:
more dispersed wavelet maxima, breathier voice), with COVAREP's `mdq`
through the covarepr package; it requires covarepr. The per-GCI values
are resampled to a 100 Hz grid so the track can sit alongside other
`trk_*` tracks. Audio is read at full bit depth, channel 1, and is not
resampled or normalised.

## Usage

``` r
trk_covarep_mdq(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  minF = 50,
  maxF = 500,
  f0mean = NULL,
  toFile = FALSE,
  explicitExt = "mdq",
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

  Numeric. F0 range of the SRH estimate that gives `F0mean`, in Hz.
  Defaults 50 and 500 (COVAREP's script values).

- f0mean:

  Numeric or `NULL`. Mean F0 in Hz for SE-VQ; `NULL` (default) estimates
  it from SRH as described above. A single value, used for every file.

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the number
  written invisibly. If `FALSE`, return an `AsspDataObj`. Default
  `FALSE`.

- explicitExt:

  Character. Output file extension. Default `"mdq"`.

- outputDirectory:

  The directory where the slice file should be stored. If not defiled
  (NULL), the sparse slice file will placed in the same folder as the
  media file.

- verbose:

  Logical. Show a progress bar (sequential path) or a progress-aware
  parallel apply (`pbapply`/`pbmcapply`, if installed).

## Value

If `toFile = FALSE`: an `AsspDataObj` with one track:

- `mdq`:

  REAL32, MDQ, n_frames x 1. Higher values indicate more dispersed
  wavelet maxima (breathier voice).

Frame rate: 100 Hz (10 ms hop); the first frame is at `beginTime`. The
object carries the sample rate of the audio as `origFreq`, the number of
GCIs as `n_gci` and the mean F0 used as `F0mean` (these two attributes
are not written to a file). If `toFile = TRUE`: the number of files
written, invisibly. A file that fails (too few GCIs, no voiced frames
when `f0mean` is `NULL`, digitally silent, too short) gives a warning
and `NULL` (`FALSE` when writing); the batch continues.

## Details

The chain is the one MATLAB Voice Analysis Toolkit uses; given the same
GCIs it is exact against the MATLAB toolkit on the Toolkit's test
recording:

1.  GCIs as in
    [`trk_covarep_gci_se_vq`](https://humlab-speech.github.io/superassp/reference/trk_covarep_gci_se_vq.md)
    (F0mean from SRH,
    [`covarepr::cvp_se_vq()`](https://humlab-speech.github.io/covarepr/reference/cvp_se_vq.html)).

2.  LP residual
    `covarepr::cvp_lpcresidual(x, round(0.025 fs), round(0.005 fs), round(fs / 1000) + 2)`,
    the one SE-VQ uses.

3.  `covarepr::cvp_mdq(res, fs, (gci - 1) / fs)`, one MDQ value per GCI
    (0 at a GCI where a full local period is not available, for instance
    the first and last).

4.  Linear interpolation
    ([`stats::approx`](https://rdrr.io/r/stats/approxfun.html), constant
    beyond the first and last GCI) of the per-GCI values onto a 10 ms
    grid starting at `beginTime`. The number of frames is
    `max(1, floor(n_samples / round(0.01 fs)))`.

This is the output grid of the removed `trk_mdq_vat()`, whose values
this wrapper reproduces closely. That function was a port with its own
SE-VQ (467 GCIs against the Toolkit's 430 on its test recording); here
the GCIs are the Toolkit's. There is no variable-F0 or creak option and
the MDQ is not computed for GCIs supplied by the user. The per-GCI MDQ
equals MATLAB COVAREP in the committed golden fixtures, except at 3 of
29 GCIs of the 44.1 kHz excerpt, where the wavelet maximum falls one
sample away (MDQ differs by up to 0.016; the cause is covarepr's LP
residual at order 46, not the MDQ code); see
`tests/testthat/golden/covarep`. MDQ is computed at every GCI that SE-VQ
returns, voiced or not: the track is linearly interpolated across
unvoiced gaps, is ramped to 0 at the track ends (the first and last GCI
get 0) and is not meaningful outside voiced regions.

## References

Kane, J. and Gobl, C. (2013). Wavelet maxima dispersion for breathy to
tense voice discrimination. *IEEE Transactions on Audio, Speech, and
Language Processing*, 21(6), 1170-1179.

## See also

[`trk_covarep_gci_se_vq`](https://humlab-speech.github.io/superassp/reference/trk_covarep_gci_se_vq.md)

## Examples

``` r
if (FALSE) { # \dontrun{
trk_covarep_mdq(
  system.file("samples", "sustained", "a1.wav", package = "superassp"),
  toFile = FALSE
)
} # }
```
