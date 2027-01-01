# D4C Aperiodicity Estimation (WORLD, via worldr)

Estimates per-frame, per-frequency aperiodicity using D4C from the WORLD
vocoder through
[`harvest`](https://humlab-speech.github.io/worldr/reference/harvest.html)
and [`d4c`](https://humlab-speech.github.io/worldr/reference/d4c.html).
Aperiodicity is 0 for a purely periodic voice and 1 for a fully
aperiodic/noisy signal. The output is an `AsspDataObj` with an
`aperiodicity` track (`n_frames` by `fft_size / 2 + 1`). All formats
supported by av are accepted; audio is decoded at full resolution
without int16 quantisation.

## Usage

``` r
trk_d4c(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  windowShift = 5,
  minF = 60,
  maxF = 400,
  threshold = 0.85,
  toFile = FALSE,
  explicitExt = "ap",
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

- threshold:

  Numeric. D4C voicing/aperiodicity clipping threshold, 0-1. Default
  0.85.

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the count
  written invisibly. If `FALSE`, return an `AsspDataObj`. Default
  `FALSE`.

- explicitExt:

  Character. Output extension. Default `"ap"`.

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

If `toFile = FALSE`, an `AsspDataObj` with an `aperiodicity` track
(0-1), or a list for multiple files. Frame rate is `1000 / windowShift`
Hz. If `toFile = TRUE`, the number of files written.

## Examples

``` r
wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
# \donttest{
ap <- trk_d4c(wav, toFile = FALSE, verbose = FALSE)
dim(ap$aperiodicity)
#> [1]  808 1025
# }
```
