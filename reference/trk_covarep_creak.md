# Detect creaky voice (vocal fry) per 10 ms frame

Estimates the probability of creaky phonation every 10 ms with the
neural network of Drugman, Kane and Gobl (Kane et al. 2013) , and a
binary decision. Prefer this over HNR-based measures when distinguishing
creak from breathiness. The computation is done by the covarepr package
(a port of MATLAB COVAREP's `detect_creaky_voice`); it requires
covarepr. Audio is read at full bit depth, channel 1, and is not
resampled. The wrapper does *not* correct signal polarity (MATLAB
COVAREP's pipeline runs the detector on `polarity * x`; use
[`lst_polarity`](https://humlab-speech.github.io/superassp/reference/lst_polarity.md)
first and invert the input if it returns -1).

## Usage

``` r
trk_covarep_creak(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  toFile = FALSE,
  explicitExt = "crk",
  outputDirectory = NULL,
  verbose = TRUE,
  segment = TRUE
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

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the number
  written invisibly. If `FALSE`, return an `AsspDataObj`. Default
  `FALSE`.

- explicitExt:

  Character. Output file extension. Default `"crk"`.

- outputDirectory:

  The directory where the slice file should be stored. If not defiled
  (NULL), the sparse slice file will placed in the same folder as the
  media file.

- verbose:

  Logical. Show a progress bar (sequential path) or a progress-aware
  parallel apply (`pbapply`/`pbmcapply`, if installed).

- segment:

  Logical. Analyse signals of 10000 samples or more in non-overlapping
  pieces below 10000 samples (default `TRUE`); see Details. `FALSE`
  analyses the signal in one call, as MATLAB does, and gives a warning
  for signals of 10000 samples or more.

## Value

If `toFile = FALSE`: an `AsspDataObj` with tracks:

- `creak_pp`:

  REAL64, creak probability (network output), 0-1, n_frames x 1. Values
  above 0.5 indicate creak.

- `creak_bin`:

  REAL64, creak decision (0 = non-creaky, 1 = creaky): the probability,
  median-filtered over 3 frames, above 0.3.

Frame rate: 100 Hz. Frame `i` is at sample number `round(i * 0.01 * fs)`
(1-based, the *end* of the `i`-th 10 ms of the window), so
`start_time = beginTime + sample[1] / fs` (0.01 s at the first frame).
The returned object carries the 100 Hz rate nominally; at rates where 10
ms is not a whole number of samples (e.g. 22.05 kHz) the true spacing
alternates by one sample. If `toFile = TRUE`: the number of files
written, returned invisibly. A file that fails (unreadable, shorter than
two 10 ms frames, ...) gives a warning and `NULL` in its slot; other
files still run.

## Details

**Deliberate deviation from COVAREP for long signals.** The detector's
band-pass is applied with `filtfilt`. MATLAB's `filtfilt` changes
algorithm at 10000 samples and covarepr's `filtfilt` agrees with
MATLAB's only below that length. With `segment = TRUE` a signal of 10000
samples or more is cut into equal, non-overlapping pieces below 10000
samples, each a whole number of 10 ms hops (the last also holds the
sub-hop remainder), so that the per-piece frame grids join into one 10
ms grid. Each piece is analysed separately and the sample numbers are
offset by the piece start. Every piece is therefore exactly COVAREP's
result on that piece, but the band-pass filter restarts at each
boundary, so frames near the boundaries differ from COVAREP's single
call on the whole signal. Measured on the 4 s test vowel `a1`, the
segmented default disagrees with MATLAB's single call on 21.6 % of the
binary decisions (largest probability error 0.757), while
`segment = FALSE` reproduced all decisions with a probability error of
about 1.3e-10. `segment = FALSE` makes the single call, as MATLAB does,
and warns for signals of 10000 samples or more, because covarepr's
`filtfilt` parity with MATLAB is established only below that length; it
held on that file but is not guaranteed on every signal. Signals below
10000 samples are not affected by `segment`.

Silent-input behaviour applies per piece: a digitally silent (all-zero)
piece gives `creak_pp = creak_bin = 0` on its frames and one warning
naming the pieces' start times; only if every piece is silent is the
file skipped (warning and `NULL`), as for a silent signal below 10000
samples.

The detector's band-pass is unstable from 22.05 kHz (also in MATLAB):
input at 22.05 kHz or above gives a warning (once per file). covarepr
may then error (for example “power contour is all zero or infinite” at
32 kHz, or “frame and window lengths differ” at 22.05 kHz on noise); the
file is then skipped with a warning and `NULL`, not returned with
degraded values. Resample to 16 kHz or lower first. Any other covarepr
error on a piece of a segmented signal likewise skips the whole file.
Rates without a tabulated filter design (anything but 8, 11.025, 16,
22.05, 32, 44.1, 48 and 96 kHz) give a warning that parity with COVAREP
is not established.

## References

Kane J, Drugman T, Gobl C (2013). “Improved automatic detection of
creak.” *Computer Speech and Language*, **27**(4), 1028–1047. ISSN
0885-2308.
[doi:10.1016/j.csl.2012.11.002](https://doi.org/10.1016/j.csl.2012.11.002)
. Kane-Drugman creaky voice detection combining acoustic features with
an ANN classifier.

## Examples

``` r
if (FALSE) { # \dontrun{
trk_covarep_creak(
  system.file("samples", "sustained", "a1.wav", package = "superassp"),
  toFile = FALSE
)
} # }
```
