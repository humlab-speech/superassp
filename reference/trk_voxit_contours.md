# Voxit contour tracks (via voxitr)

Exposes the frame-aligned contours from
[`voxit_prep`](https://humlab-speech.github.io/voxitr/reference/voxit_prep.html)
as tracks in an `AsspDataObj`: SAcC F0 and voicing (`f0`, `vuv`), WORLD
Harvest F0 and voicing (`f0_world`, `vuv_world`), and the WORLD
spectral-envelope intensity in dB relative to the recording's maximum
(`intensity`, equal to Voxit's `Intensity` contour). When
`include_sps = TRUE` (default) the Voxit speech / pause indicator is
added as `sps` (1 speech, 0 pause). When `spect_keep = TRUE` the
CheapTrick power spectrogram and D4C aperiodicity are added as
`spectrogram` and `aperiodicity`. Frames are 5 ms apart (200 Hz).

## Usage

``` r
trk_voxit_contours(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  include_sps = TRUE,
  spect_keep = FALSE,
  sacc_resynth = FALSE,
  toFile = FALSE,
  explicitExt = "vxc",
  outputDirectory = NULL,
  verbose = TRUE,
  parallel = NULL,
  n_cores = NULL
)
```

## Arguments

- listOfFiles:

  Character vector of audio file paths.

- beginTime:

  Numeric. Start of analysis window in seconds. Default 0.

- endTime:

  Numeric. End of analysis window in seconds. Default 0 (end of file).

- include_sps:

  Logical. Add the `sps` speech/pause contour from
  [`voxit_analysis`](https://humlab-speech.github.io/voxitr/reference/voxit_analysis.html)
  with `lenient = TRUE`. If Voxit cannot derive it (a recording without
  voicing), a warning is issued and the other tracks are still returned.
  Default `TRUE`.

- spect_keep:

  Logical. Add the `spectrogram` and `aperiodicity` tracks returned by
  [`voxit_prep`](https://humlab-speech.github.io/voxitr/reference/voxit_prep.html)
  with `spect_keep = TRUE`. Default `FALSE`.

- sacc_resynth:

  Logical. Passed to
  [`voxit_prep`](https://humlab-speech.github.io/voxitr/reference/voxit_prep.html):
  replace the WORLD F0 in voiced SAcC frames with SAcC's F0 before
  returning `f0_world`/`vuv_world`. Default `FALSE`.

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the count
  written invisibly. If `FALSE`, return an `AsspDataObj`. Default
  `FALSE`.

- explicitExt:

  Character. Output extension. Default `"vxc"`.

- outputDirectory:

  Character. Output directory; `NULL` writes beside the input.

- verbose:

  Logical. Show progress. Default `TRUE`.

- parallel:

  Logical. Use parallel processing for multiple files. `NULL` enables it
  automatically for two or more files.

- n_cores:

  Integer. Number of cores; `NULL` uses `detectCores() - 1`.

## Value

If `toFile = FALSE`, an `AsspDataObj` with tracks `f0`, `f0_world`,
`vuv`, `vuv_world`, `intensity`, optionally `sps`, and with
`spect_keep = TRUE` also `spectrogram` and `aperiodicity`; or a list for
multiple files. Frame rate is 200 Hz. If `toFile = TRUE`, the number of
files written.

## Examples

``` r
wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
# \donttest{
c <- trk_voxit_contours(wav, toFile = FALSE, verbose = FALSE)
head(as.data.frame(c))
#>   frame_time f0 f0_world vuv vuv_world intensity sps
#> 1      0.000  0        0   0         0 -33.82858   0
#> 2      0.005  0        0   0         0 -28.34881   0
#> 3      0.010  0        0   0         0 -28.96065   0
#> 4      0.015  0        0   0         0 -30.70683   0
#> 5      0.020  0        0   0         0 -36.62350   0
#> 6      0.025  0        0   0         0 -41.07599   0
# }
```
