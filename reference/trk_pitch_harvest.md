# Harvest Pitch Tracking (WORLD, via worldr)

Extracts F0 using the Harvest algorithm from the WORLD vocoder through
[`harvest`](https://humlab-speech.github.io/worldr/reference/harvest.html).
Harvest is robust and accurate for speech analysis and is the usual F0
front end for CheapTrick and D4C. All formats supported by av are
accepted; audio is decoded at full resolution without int16
quantisation.

## Usage

``` r
trk_pitch_harvest(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  windowShift = 10,
  minF = 60,
  maxF = 400,
  toFile = FALSE,
  explicitExt = "f0",
  outputDirectory = NULL,
  verbose = TRUE,
  parallel = NULL,
  n_cores = NULL,
  include_voicing = TRUE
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

  Numeric. Frame shift in milliseconds (default 10).

- minF:

  Numeric. Lowest F0 to look for in Hz (default 60).

- maxF:

  Numeric. Highest F0 to look for in Hz (default 400).

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the count
  written invisibly. If `FALSE`, return an `AsspDataObj` (or a list for
  several files). Default `FALSE`.

- explicitExt:

  Character. Output extension. Default `"f0"`.

- outputDirectory:

  Character. Output directory; `NULL` writes beside the input.

- verbose:

  Logical. Show progress. Default `TRUE`.

- parallel:

  Logical. Use parallel processing for multiple files. `NULL` enables it
  automatically for two or more files.

- n_cores:

  Integer. Number of cores; `NULL` uses `detectCores() - 1`.

- include_voicing:

  Logical. Add a `voicing` track (1 voiced, 0 unvoiced) from
  [`worldr::harvest()`](https://humlab-speech.github.io/worldr/reference/harvest.html)'s
  `vuv`. Default `TRUE`; set `FALSE` for the single `f0` track.

## Value

If `toFile = FALSE`, an `AsspDataObj` with an `f0` track (Hz, 0 for
unvoiced frames) and, when `include_voicing = TRUE`, a `voicing` track
(1 voiced, 0 unvoiced); or a list of them for multiple files. Frame rate
is `1000 / windowShift` Hz. If `toFile = TRUE`, the number of files
written.

## Examples

``` r
wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
# \donttest{
f0 <- trk_pitch_harvest(wav, toFile = FALSE, verbose = FALSE)
head(as.data.frame(f0))
#>   frame_time f0 voicing
#> 1       0.00  0       0
#> 2       0.01  0       0
#> 3       0.02  0       0
#> 4       0.03  0       0
#> 5       0.04  0       0
#> 6       0.05  0       0
trk_pitch_harvest(wav, minF = 75, maxF = 300, toFile = FALSE, verbose = FALSE)
#> In-memory Assp Data Object
#> Format: SSFF (binary)
#> 404 records at 100 Hz
#> Duration: 4.040000 s
#> Number of tracks: 2 
#>   f0 (1 fields)
#>   voicing (1 fields)
# }
```
