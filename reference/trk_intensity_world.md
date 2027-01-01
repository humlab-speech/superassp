# WORLD Intensity Contour (via worldr)

Computes the WORLD spectral-envelope intensity contour through
[`harvest`](https://humlab-speech.github.io/worldr/reference/harvest.html)
and
[`envelope_power`](https://humlab-speech.github.io/worldr/reference/envelope_power.html).
The envelope is CheapTrick's power spectrum summed over frequency and
divided by the largest envelope value in the recording, so the result is
relative to the recording (not calibrated dB SPL, and not comparable
across recordings). With `dB = TRUE` (the default) the track is
`10 * log10()` of that relative power, matching Voxit's intensity
contour; with `dB = FALSE` it is the linear relative power returned by
[`envelope_power`](https://humlab-speech.github.io/worldr/reference/envelope_power.html).
For Praat's calibrated dB SPL contour use
[`trk_intensity`](https://humlab-speech.github.io/superassp/reference/trk_intensity.md).

## Usage

``` r
trk_intensity_world(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  windowShift = 5,
  minF = 71,
  maxF = 800,
  q1 = -0.15,
  f0_floor = 71,
  fft_size = NULL,
  dB = TRUE,
  toFile = FALSE,
  explicitExt = "wint",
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

- windowShift:

  Numeric. Frame shift in milliseconds. Default 5.

- minF:

  Numeric. Lowest F0 for the internal Harvest pass. Default 71.

- maxF:

  Numeric. Highest F0 for the internal Harvest pass. Default 800.

- q1:

  Numeric. Spectral recovery parameter. Default -0.15.

- f0_floor:

  Numeric. Lower F0 bound used to choose the FFT size. Default 71;
  `NULL` uses worldr's default.

- fft_size:

  Numeric. Explicit even FFT size. Overrides `f0_floor`. Must match the
  size used by
  [`trk_cheap_trick`](https://humlab-speech.github.io/superassp/reference/trk_cheap_trick.md)
  when the two outputs will be used together. Default `NULL`.

- dB:

  Logical. Return `10 * log10()` relative power instead of linear
  relative power. Default `TRUE`.

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the count
  written invisibly. If `FALSE`, return an `AsspDataObj`. Default
  `FALSE`.

- explicitExt:

  Character. Output extension. Default `"wint"`.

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

If `toFile = FALSE`, an `AsspDataObj` with an `intensity` track (REAL32,
dB relative to the recording's maximum envelope power when `dB = TRUE`,
otherwise linear relative power), or a list for multiple files. Frame
rate is `1000 / windowShift` Hz. If `toFile = TRUE`, the number of files
written.

## Examples

``` r
wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
# \donttest{
i <- trk_intensity_world(wav, toFile = FALSE, verbose = FALSE)
head(as.data.frame(i))
#>   frame_time intensity
#> 1      0.000 -33.82858
#> 2      0.005 -28.34881
#> 3      0.010 -28.96065
#> 4      0.015 -30.70683
#> 5      0.020 -36.62350
#> 6      0.025 -41.07599
# }
```
