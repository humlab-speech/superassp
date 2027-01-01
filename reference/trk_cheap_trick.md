# CheapTrick Spectral Envelope Estimation (WORLD, via worldr)

Estimates the spectral envelope with CheapTrick from the WORLD vocoder
through
[`harvest`](https://humlab-speech.github.io/worldr/reference/harvest.html)
and
[`cheaptrick`](https://humlab-speech.github.io/worldr/reference/cheaptrick.html).
The output is an `AsspDataObj` with a multi-column `sp` track (power,
`n_frames` by `fft_size / 2 + 1`). The FFT size follows WORLD's formula
from `fs` and `f0_floor`; the default `f0_floor = 71` matches worldr's
default. All formats supported by av are accepted; audio is decoded at
full resolution without int16 quantisation.

## Usage

``` r
trk_cheap_trick(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  windowShift = 5,
  minF = 60,
  maxF = 400,
  q1 = -0.15,
  f0_floor = 71,
  toFile = FALSE,
  explicitExt = "sp",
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

  Numeric. Lowest F0 for the internal Harvest pass. Default 60.

- maxF:

  Numeric. Highest F0 for the internal Harvest pass. Default 400.

- q1:

  Numeric. Spectral recovery parameter. Default -0.15.

- f0_floor:

  Numeric. Lower F0 bound used to choose the FFT size. Default 71;
  `NULL` uses worldr's default. For example, 16 kHz audio with 71 Hz
  gives `fft_size = 1024` and 513 spectral coefficients.

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the count
  written invisibly. If `FALSE`, return an `AsspDataObj`. Default
  `FALSE`.

- explicitExt:

  Character. Output extension. Default `"sp"`.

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

If `toFile = FALSE`, an `AsspDataObj` with an `sp` track (frames by
`fft_size / 2 + 1`), or a list for multiple files. Frame rate is
`1000 / windowShift` Hz. If `toFile = TRUE`, the number of files
written.

## Examples

``` r
wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
# \donttest{
sp <- trk_cheap_trick(wav, toFile = FALSE, verbose = FALSE)
dim(sp$sp)
#> [1]  808 1025
# }
```
