# SAcC Pitch Tracking (via rsacc)

Extracts F0 and voicing probability using the SAcC (Subband
Autocorrelation Classification) tracker through
[`sacc`](https://humlab-speech.github.io/rsacc/reference/sacc.html).
SAcC is designed to be noise-robust. Frames are 25 ms long and spaced 10
ms apart; frame times in
[`rsacc::sacc()`](https://humlab-speech.github.io/rsacc/reference/sacc.html)
are the start of each frame, so add 0.0125 s to align them with the
signal. F0 is reported in half-semitone steps between 60 and about 404
Hz, with 0 marking unvoiced frames. All formats supported by av are
accepted; audio is decoded at full resolution without int16
quantisation.

## Usage

``` r
trk_pitch_sacc(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  hmm_vp = 0.1,
  toFile = FALSE,
  explicitExt = "sacc",
  outputDirectory = NULL,
  verbose = TRUE,
  parallel = NULL,
  n_cores = NULL,
  include_posteriors = FALSE
)
```

## Arguments

- listOfFiles:

  Character vector of audio file paths.

- beginTime:

  Numeric. Start of analysis window in seconds. Default 0.

- endTime:

  Numeric. End of analysis window in seconds. Default 0 (end of file).

- hmm_vp:

  Numeric. Prior weight of "no pitch" relative to a pitch value. Lower
  values call more frames voiced. Default 0.1.

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the count
  written invisibly. If `FALSE`, return an `AsspDataObj`. Default
  `FALSE`.

- explicitExt:

  Character. Output extension. Default `"sacc"`.

- outputDirectory:

  Character. Output directory; `NULL` writes beside the input.

- verbose:

  Logical. Show progress. Default `TRUE`.

- parallel:

  Logical. Use parallel processing for multiple files. `NULL` enables it
  automatically for two or more files.

- n_cores:

  Integer. Number of cores; `NULL` uses `detectCores() - 1`.

- include_posteriors:

  Logical. Add a `log_posteriors` track (one row per frame, 68 columns:
  "no pitch" followed by the 67 pitch classes from low to high) from
  [`rsacc::sacc()`](https://humlab-speech.github.io/rsacc/reference/sacc.html).
  Default `FALSE`.

## Value

If `toFile = FALSE`, an `AsspDataObj` with tracks:

- `f0`:

  REAL32, fundamental frequency in Hz (0 when unvoiced).

- `p_voiced`:

  REAL32, voicing probability before the contour search, 0-1.

- `log_posteriors`:

  REAL32, present only when `include_posteriors = TRUE`; one row per
  frame, 68 columns.

Frame rate is 100 Hz. If `toFile = TRUE`, the number of files written.

## Examples

``` r
wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
# \donttest{
f0 <- trk_pitch_sacc(wav, toFile = FALSE, verbose = FALSE)
head(as.data.frame(f0))
#>   frame_time f0   p_voiced
#> 1       0.00  0 0.05950085
#> 2       0.01  0 0.13027731
#> 3       0.02  0 0.03424933
#> 4       0.03  0 0.06289998
#> 5       0.04  0 0.37853282
#> 6       0.05  0 0.51040328
# }
```
