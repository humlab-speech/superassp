# Signal polarity detection (RESKEW algorithm)

Detects whether a recording is inverted, using the RESKEW method
(residual excitation skewness; Drugman 2013) as implemented in the
covarepr package, a port of MATLAB COVAREP's `polarity_reskew`. Requires
covarepr.

## Usage

``` r
lst_polarity(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  use_maxlpresidual = FALSE,
  toFile = FALSE,
  return_jstf = FALSE,
  verbose = TRUE
)
```

## Arguments

- listOfFiles:

  Vector of file paths (WAV, MP3, MP4, etc.) to analyze

- beginTime:

  Start time in seconds (0 for beginning of file)

- endTime:

  End time in seconds (0 for end of file)

- use_maxlpresidual:

  Logical. Use the max-LP-residual variant of RESKEW. Default FALSE.

- toFile:

  Must be FALSE; scalar output is not written to file (aborts
  otherwise).

- return_jstf:

  Logical. Return JsonTrackObj instead of data.frame? Default FALSE.
  When both toFile and return_jstf are TRUE, the file is written AND the
  object returned.

- verbose:

  Show progress messages (default: TRUE)

## Value

Data frame with columns:

- `file`: Input file basename

- `polarity`: `1L` (correct), `-1L` (inverted), or `NA_integer_` (with a
  warning) when no decision is possible (silent or too short input).

## Details

Audio is read at full bit depth (no int16 quantisation), channel 1.
Sample rates without a tabulated filter design in covarepr give a
warning (once per file and rate): parity with MATLAB COVAREP is not
established there. Multiply the signal by the result before glottal
analysis.

## Examples

``` r
if (FALSE) { # \dontrun{
# Single file
pol <- lst_polarity("speech.wav")
cat("Polarity:", pol$polarity, "\n")

# Batch process
files <- c("file1.wav", "file2.wav")
polarities <- lst_polarity(files)
} # }
```
