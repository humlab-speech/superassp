# WORLD Vocoder Resynthesis (via worldr)

Analyses an audio file with WORLD and synthesises it again using
[`harvest`](https://humlab-speech.github.io/worldr/reference/harvest.html),
[`cheaptrick`](https://humlab-speech.github.io/worldr/reference/cheaptrick.html),
[`d4c`](https://humlab-speech.github.io/worldr/reference/d4c.html) and
[`synthesis`](https://humlab-speech.github.io/worldr/reference/synthesis.html),
or their Requiem counterparts
([`d4c_requiem`](https://humlab-speech.github.io/worldr/reference/d4c.html),
[`synthesis_requiem`](https://humlab-speech.github.io/worldr/reference/synthesis_requiem.html))
when `requiem = TRUE`. This exposes the WORLD vocoder in worldr without
duplicating its analysis stages here. Use `f0_scale` to shift the pitch
contour before synthesis (e.g. 1.5 raises it by a fifth).

## Usage

``` r
lst_world_synthesis(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  windowShift = 5,
  minF = 71,
  maxF = 800,
  q1 = -0.15,
  threshold = 0.85,
  f0_scale = 1,
  requiem = FALSE,
  seeds = NULL,
  toFile = FALSE,
  explicitExt = "wav",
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

  Numeric. Lowest F0 for the internal Harvest pass and for the
  CheapTrick/D4C FFT size. Default 71.

- maxF:

  Numeric. Highest F0 for the internal Harvest pass. Default 800.

- q1:

  Numeric. CheapTrick spectral recovery parameter. Default -0.15.

- threshold:

  Numeric. D4C voicing/aperiodicity clipping threshold, 0-1. Default
  0.85.

- f0_scale:

  Numeric. Factor applied to the F0 contour before synthesis. Default 1
  (unchanged pitch). Must be positive.

- requiem:

  Logical. Use
  [`d4c_requiem`](https://humlab-speech.github.io/worldr/reference/d4c.html)
  and
  [`synthesis_requiem`](https://humlab-speech.github.io/worldr/reference/synthesis_requiem.html)
  instead of the standard D4C and synthesis path. Default `FALSE`.

- seeds:

  Optional seeds from
  [`get_seeds_signals`](https://humlab-speech.github.io/worldr/reference/synthesis_requiem.html),
  passed to
  [`synthesis_requiem`](https://humlab-speech.github.io/worldr/reference/synthesis_requiem.html).
  Only valid with `requiem = TRUE`; `NULL` lets worldr create seeds for
  each recording. Default `NULL`.

- toFile:

  Logical. Write an audio file for each input and return its path
  (invisibly); if `FALSE` return the synthesised samples and metadata.
  Default `FALSE`.

- explicitExt:

  Character. Output extension when `toFile = TRUE`. Default `"wav"`.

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

If `toFile = FALSE`, for one file a list with `samples` (numeric
vector), `fs` (sampling frequency in Hz), `method` (`"world"` or
`"requiem"`), `f0_scale`, and `n_samples`; for several files a named
list of such lists. If `toFile = TRUE`, invisibly the output path (or
vector of paths).

## Details

When `toFile = TRUE`, the synthesised waveform is written as an audio
file through
[`write_audio_bin`](https://docs.ropensci.org/av/reference/read_audio.html)
(WAV by default) and its path is returned. Samples are clipped to \[-1,
1\] before writing; without `toFile` the samples are returned as a
numeric vector.

## Examples

``` r
wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
# \donttest{
res <- lst_world_synthesis(wav, verbose = FALSE)
str(res, max.level = 1)
#> List of 5
#>  $ samples  : num [1:177944] -1.34e-08 -1.34e-08 -1.16e-08 -1.09e-08 -9.92e-09 ...
#>  $ fs       : num 44100
#>  $ method   : chr "world"
#>  $ f0_scale : num 1
#>  $ n_samples: int 177944
res <- lst_world_synthesis(wav, requiem = TRUE, f0_scale = 1.5,
                           verbose = FALSE)
# }
```
