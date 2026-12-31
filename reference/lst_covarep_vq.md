# Extract voice quality parameters (NAQ, QOQ, H1-H2, HRF, PSP) per utterance

Computes five glottal voice quality measures (NAQ, QOQ, H1-H2, HRF, PSP)
as in COVAREP (via the covarepr package) and summarises them per
utterance. For frame-by-frame trajectories see
[`trk_covarep_vq_gci`](https://humlab-speech.github.io/superassp/reference/trk_covarep_vq_gci.md).

## Usage

``` r
lst_covarep_vq(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  f0 = NULL,
  gci = NULL,
  gci_in_samples = FALSE,
  verbose = TRUE,
  toFile = FALSE,
  explicitExt = "cvq",
  outputDirectory = NULL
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

- f0:

  Optional F0 estimate used as the mean F0 for GCI detection. A scalar,
  or a vector (median of the voiced, positive values is used). NULL
  (default): estimated automatically with SRH.

- gci:

  Optional glottal closure instants (at least two, positive, finite;
  sorted internally). Numeric vector of times in seconds (default) or of
  1-based sample indices (`gci_in_samples = TRUE`). NULL: detected
  automatically with SEDREAMS.

- gci_in_samples:

  Logical; if TRUE, gci is in sample indices; if FALSE, gci is in
  seconds (default: FALSE)

- verbose:

  Logical. Show a progress bar (sequential path) or a progress-aware
  parallel apply (`pbapply`/`pbmcapply`, if installed).

- toFile:

  Logical. If TRUE, write results to JSTF file. Default FALSE.

- explicitExt:

  Character. File extension for output. Default "cvq".

- outputDirectory:

  The directory where the slice file should be stored. If not defiled
  (NULL), the sparse slice file will placed in the same folder as the
  media file.

## Value

If `toFile=FALSE` (default), for single file: Named list with voice
quality parameters. For multiple files: List of named lists (`NULL` for
skipped files). If `toFile=TRUE`, invisibly returns the path(s) to the
written JSTF file(s).

Each parameter list contains:

- `glottal_flow_max`:

  Peak glottal flow amplitude

- `glottal_flow_min`:

  Minimum glottal flow value

- `glottal_derivative_peak`:

  Maximum flow derivative (MFDR)

- `NAQ`:

  Median Normalized Amplitude Quotient

- `QOQ`:

  Median Quasi-Open Quotient

- `H1_H2`:

  Median first two harmonics difference in dB

- `HRF`:

  Median Harmonic Richness Factor

- `PSP`:

  Median Parabolic Spectral Parameter

## Details

The pipeline is COVAREP's: polarity detection (RESKEW), SEDREAMS glottal
closure instants (or the supplied `gci`), IAIF ((Alku 1992) ) anchored
on the closure instants, then
[`covarepr::cvp_get_vq_params()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vq_params.html)
gives one value of each measure per closure instant. Each reported
measure is the median over the instants with a valid (non-zero) value;
instants whose period lies outside 20-500 Hz give 0 in covarepr and are
ignored, and `NA` is returned when no instant is valid. Fewer than two
closure instants (e.g. no voiced frames) give a warning and `NULL` for
that file; other files in a batch are still processed. The sample rate
must be a whole number of Hz.

The median over non-zero values deviates from the covarepr vignette
(median over all finite values, zeros included). HRF on flat-spectrum
frames is 24 on macOS/Linux and may be 0 on Windows (covarepr QUIRKS;
not verified here), so when such frames occur the non-zero median of HRF
can depend on the platform.

Unit conventions: instants are `gci / fs` seconds with `gci` a 1-based
sample index (the first sample is at 1/fs), relative to the start of the
analysed window. covarepr reports the time of each value one sample
after its instant (COVAREP convention); this function does not use those
times.

## References

(Alku 1992)

(Kane and Gobl 2013)

## See also

[`trk_covarep_iaif`](https://humlab-speech.github.io/superassp/reference/trk_covarep_iaif.md)
for glottal waveforms,
[`trk_pitch_srh`](https://humlab-speech.github.io/superassp/reference/trk_pitch_srh.md)
for F0 estimation

## Examples

``` r
if (FALSE) { # \dontrun{
# Automatic F0 and GCIs
vq <- lst_covarep_vq("vowel.wav")
print(vq$HRF)
print(vq$PSP)

# With a known mean F0 for GCI detection
vq <- lst_covarep_vq("vowel.wav", f0 = 150)
print(vq$H1_H2)

# Batch processing
files <- c("a.wav", "e.wav", "i.wav", "o.wav", "u.wav")
vq_all <- lst_covarep_vq(files)
} # }
```
