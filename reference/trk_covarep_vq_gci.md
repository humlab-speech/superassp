# Track GCI-anchored voice quality measures as a time series

Computes five glottal voice quality parameters (NAQ, QOQ, H1H2, HRF,
PSP) at each glottal closure instant and interpolates them onto a
regular 10 ms frame grid. GCIs are detected automatically via SEDREAMS
when not supplied. Use this function for time-varying voice quality
trajectories; for scalar summaries see
[`lst_covarep_vq()`](https://humlab-speech.github.io/superassp/reference/lst_covarep_vq.md).

## Usage

``` r
trk_covarep_vq_gci(
  listOfFiles,
  gci_times = NULL,
  beginTime = 0,
  endTime = 0,
  toFile = FALSE,
  explicitExt = "vqg",
  outputDirectory = NULL,
  verbose = TRUE
)
```

## Arguments

- listOfFiles:

  Character vector of audio file paths. Any format supported by av is
  accepted; non-native inputs are transcoded automatically.

- gci_times:

  Optional numeric vector (or list of vectors, one per file, `NULL`
  entries allowed) of GCI times in seconds, `gci / fs` with `gci` a
  1-based sample index (the first sample is at 1/fs), relative to the
  start of the analysed window. They must be finite and positive; they
  are sorted and de-duplicated and at least two are needed. If `NULL`
  (default), GCIs are computed internally via SEDREAMS (mean F0 from
  SRH).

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

  Logical. If `TRUE`, write SSFF output files and return the number of
  files written invisibly. If `FALSE`, return an `AsspDataObj`. Default
  `FALSE`.

- explicitExt:

  Character. Output file extension. Default `"vqg"`.

- outputDirectory:

  The directory where the slice file should be stored. If not defiled
  (NULL), the sparse slice file will placed in the same folder as the
  media file.

- verbose:

  Logical. Show a progress bar (sequential path) or a progress-aware
  parallel apply (`pbapply`/`pbmcapply`, if installed).

## Value

If `toFile = FALSE`: an `AsspDataObj` with tracks:

- `naq`:

  REAL32, Normalized Amplitude Quotient, n_frames × 1. Low = creaky,
  high = breathy. Over the package's eight golden test recordings, 90 %
  of non-zero values lie in 0.02–0.16 (maximum 0.19).

- `qoq`:

  REAL32, Quasi-Open Quotient, n_frames × 1. Fraction of pitch period in
  open phase. Over the golden recordings, 90 % of non-zero values lie in
  0.09–0.66; isolated frames reach about 3.

- `h1h2`:

  REAL32, H1–H2 spectral difference in dB, n_frames × 1. Positive =
  brighter/breathier, negative = darker/creakier. Over the golden
  recordings, 90 % of non-zero values lie in -2.7 to 5.4 dB (extremes
  -28 and 10 dB).

- `hrf`:

  REAL32, Harmonic Richness Factor, dimensionless, n_frames × 1. Not
  bounded by 1: over the golden recordings, 90 % of values lie in 22–76
  (maximum 152); an impulse-train glottal flow gives about 40.

- `psp`:

  REAL32, Parabolic Spectral Peak, dimensionless, n_frames × 1. Over the
  golden recordings, 90 % of non-zero values lie in 0.07–0.40 (maximum
  0.79).

Frame rate: 100 Hz (10 ms grid), `origFreq` = audio sample rate. If
`toFile = TRUE`: the number of files written, invisibly. With several
files and `toFile = FALSE` a list is returned (`NULL` for failed files).

## Details

The pipeline is COVAREP's, via the covarepr package: polarity (RESKEW),
SEDREAMS closure instants, IAIF anchored on them, then
[`covarepr::cvp_get_vq_params()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vq_params.html).
Values are linearly interpolated at the instants `gci / fs` (covarepr
stamps each value one sample after its instant; that stamp is not used)
to the 10 ms grid; instants with a zero value (period outside 20-500 Hz)
are ignored, and all-zero output results when none remains. A file with
fewer than two closure instants (e.g. no voiced frames) gives a warning
and `NULL`; the rest of a batch is still processed. The sample rate must
be a whole number of Hz.

## References

There are no references for Rd macro `\insertAllCites` on this help
page.

## Examples

``` r
if (FALSE) { # \dontrun{
trk_covarep_vq_gci(
  system.file("samples", "sustained", "a1.wav", package = "superassp"),
  toFile = FALSE
)
} # }
```
