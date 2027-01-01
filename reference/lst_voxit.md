# Extract Voxit prosodic complexity measures (via voxitr)

Computes the Voxit prosodic measures from audio files through
[`voxit_prep`](https://humlab-speech.github.io/voxitr/reference/voxit_prep.html)
and
[`voxit_analysis`](https://humlab-speech.github.io/voxitr/reference/voxit_analysis.html).
SAcC supplies pitch and voicing and WORLD supplies the spectral
envelope/intensity contour, as in the MATLAB Voxit toolbox. The default
result contains the 16 measures written by Voxit; Gentle and Drift
measures are added when those files are supplied, and `full = TRUE`
returns every scalar measure that
[`voxitr::voxit_analysis()`](https://humlab-speech.github.io/voxitr/reference/voxit_analysis.html)
produces.

## Usage

``` r
lst_voxit(
  listOfFiles,
  alignmentFiles = NULL,
  driftFiles = NULL,
  beginTime = 0,
  endTime = 0,
  lenient = FALSE,
  full = FALSE,
  verbose = TRUE,
  parallel = TRUE,
  n_cores = NULL,
  toFile = FALSE,
  return_jstf = FALSE,
  explicitExt = "vxt",
  outputDirectory = NULL
)
```

## Arguments

- listOfFiles:

  Character vector of audio file paths.

- alignmentFiles:

  Optional character vector of Gentle alignment CSV files, one per audio
  file. Two formats are accepted: the legacy `word,start,end` table with
  a header, and Gentle's headerless `word,aligned,start,end` table.
  Word-based Voxit measures (WPM and pause statistics) and the
  `Complexity*` measures that use Gentle data are added when this is
  supplied.

- driftFiles:

  Optional character vector of Drift CSV files, one per audio file, with
  a header and the columns `time` and `F0` as written by the Drift pitch
  tracker.

- beginTime:

  Numeric. Start of analysis window in seconds (default 0).

- endTime:

  Numeric. End of analysis window in seconds (default 0 = end of file).

- lenient:

  Logical. Passed to
  [`voxit_analysis`](https://humlab-speech.github.io/voxitr/reference/voxit_analysis.html).
  The original Voxit cannot analyse recordings with a single voiced
  stretch (such as a sustained vowel) or no quiet pause; with
  `lenient = TRUE` the measures that can be computed are returned
  instead of an error. Default `FALSE`.

- full:

  Logical. Return all scalar measures from
  [`voxit_analysis`](https://humlab-speech.github.io/voxitr/reference/voxit_analysis.html)
  (including `f0Range`, `IntensityMean`, `Corrf0Intensity`, Drift and
  Gentle measures) instead of the 16 Voxit CSV measures plus
  Gentle/Drift measures. Default `FALSE`.

- verbose:

  Logical. Show progress and warnings. Default `TRUE`.

- parallel:

  Logical. Use parallel processing for multiple files. Default `TRUE`.

- n_cores:

  Integer. Number of cores (default: auto-detect).

- toFile:

  Logical. Write JSTF files (default: `FALSE`).

- return_jstf:

  Logical. Return a `JsonTrackObj` instead of a named list. When both
  `toFile` and `return_jstf` are `TRUE`, the file is written and the
  object is returned.

- explicitExt:

  Character. Output extension (default `"vxt"`).

- outputDirectory:

  Character. Output directory (default: `NULL`, beside the input file).

## Value

If `toFile = FALSE` and `return_jstf = FALSE`: for one file, a named
list of measures; for several files, a named list with one such list per
file. If `toFile = TRUE`, invisibly the output path (or vector of paths)
unless `return_jstf = TRUE`. If `return_jstf = TRUE`, a `JsonTrackObj`
(or a list of them). A file that cannot be analysed gives a warning and
a list of `NA` measures (or an all-`NA` JSTF slice).

## Breaking change from earlier versions

Earlier versions of `lst_voxit()` computed a separate 20-field feature
set using a bundled approximation of Harvest/WORLD and did not use SAcC.
This version follows Voxit: field names, values, and the handling of
sustained vowels change. `minF` and `maxF` are no longer arguments;
Voxit's reference settings (SAcC pitch and WORLD defaults) are used. See
`NEWS.md` for the old-to-new field map.

## Examples

``` r
if (FALSE) { # \dontrun{
# Signal-based Voxit measures
measures <- lst_voxit("speech.wav")
measures[c("f0Mean", "f0Range95percent", "PauseCount", "Dynamism")]

# Add Gentle word-level measures
measures <- lst_voxit("speech.wav", alignmentFiles = "speech.gentle.csv")
measures$wpm

# Sustained vowel: use lenient = TRUE
f <- system.file("samples", "sustained", "a1.wav", package = "superassp")
lst_voxit(f, lenient = TRUE, verbose = FALSE)
} # }
```
