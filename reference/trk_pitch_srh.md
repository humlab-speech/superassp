# Track fundamental frequency using the Summation of Residual Harmonics (SRH)

Extracts F0 and a voiced/unvoiced decision using SRH (Drugman & Alwan
2011), a two-pass harmonic-summation pitch estimator operating on the
LPC residual. SRH is robust in noisy conditions and produces an
integrated VAD decision. The computation is done by the covarepr package
(a port of MATLAB COVAREP's `pitch_srh`); it requires covarepr. Audio is
read at full bit depth, channel 1, and is not resampled here: covarepr
resamples signals above 16 kHz internally and leaves lower rates (e.g. 8
kHz) untouched.

## Usage

``` r
trk_pitch_srh(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  minF = 50,
  maxF = 500,
  windowShift = 10,
  toFile = FALSE,
  explicitExt = "srh",
  outputDirectory = NULL,
  verbose = TRUE
)
```

## Arguments

- listOfFiles:

  Character vector of audio file paths. Any format supported by av is
  accepted; non-native inputs are transcoded automatically.

- beginTime:

  Start time for the extracted portion in seconds. Default 0 (beginning
  of signal). Note: uses `beginTime`/`endTime` (seconds) matching DSP
  function conventions, unlike
  [`read_audio()`](https://humlab-speech.github.io/superassp/reference/read_audio.md)
  which uses `begin`/`end`.

- endTime:

  The end time of the section of the sound files that should be analysed
  (in seconds). Use 0 for end of file.

- minF:

  Numeric. Lowest F0 to consider in Hz. Default 50.

- maxF:

  Numeric. Highest F0 to consider in Hz. Default 500.

- windowShift:

  Frame shift in ms. Default 10.

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the count
  written. If `FALSE`, return an `AsspDataObj` (a list for several
  files). Default `FALSE`.

- explicitExt:

  By default, a character "d" will be prepended to the file name suffix
  when writing the output to file. The user can also specify an explicit
  extension which will be used instead.

- outputDirectory:

  The directory where the slice file should be stored. If not defiled
  (NULL), the sparse slice file will placed in the same folder as the
  media file.

- verbose:

  Logical. Show a progress bar (sequential path) or a progress-aware
  parallel apply (`pbapply`/`pbmcapply`, if installed).

## Value

If `toFile = FALSE`: an `AsspDataObj` with tracks:

- `f0`:

  REAL64, fundamental frequency in Hz, n_frames x 1. Zero indicates
  unvoiced frames (SRH F0 estimate times the voicing decision).

- `vad`:

  REAL64, voiced/unvoiced decision (0 = unvoiced, 1 = voiced).

- `srh`:

  REAL64, SRH value (strength of the harmonic evidence).

Frame rate: `1000 / windowShift` Hz. Frames are 100 ms long; the first
frame is centred `time[1]` seconds into the analysed window (0.05 s for
the default settings), so `start_time = beginTime + time[1]`. If
`toFile = TRUE`: integer count of files written, returned invisibly. A
file that fails (unreadable, shorter than 100 ms, ...) gives a warning
and `NULL` (or `FALSE` counted as not written); other files still run.

## Details

The wrapper does *not* correct signal polarity. MATLAB COVAREP's
pipeline runs SRH on `polarity * x`; for a recording that may be
inverted, call
[`lst_polarity`](https://humlab-speech.github.io/superassp/reference/lst_polarity.md)
first and invert the input if it returns -1.

A signal without voiced frames (silence, noise) gives a warning ("no
voiced frames") and a valid all-unvoiced object. A file that cannot be
analysed gives a warning and `NULL` in its slot; in multi-file results
slots keep the position of `listOfFiles`.

## References

(Drugman and Alwan 2011)

## Examples

``` r
if (FALSE) { # \dontrun{
# Extract F0 using SRH
trk_pitch_srh("recording.wav")

# Process with custom F0 range
trk_pitch_srh("speech.wav", minF = 80, maxF = 300)
} # }
```
