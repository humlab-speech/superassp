# Extract glottal flow waveform using Iterative Adaptive Inverse Filtering (IAIF)

Separates the glottal source from the vocal tract contribution using
IAIF (Alku 1992) . Returns the glottal flow and its derivative at the
audio sample rate (one value per sample), for voice quality analysis.
The computation is done by the covarepr package (a port of MATLAB
COVAREP's `iaif_gci` and `iaif_ola`); it requires covarepr. Audio is
read at full bit depth, channel 1, and is not resampled.

## Usage

``` r
trk_covarep_iaif(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  method = c("gci", "ola"),
  order_vt = NULL,
  order_gl = NULL,
  leaky_coef = 0.99,
  hpfilt = TRUE,
  toFile = FALSE,
  explicitExt = "glf",
  outputDirectory = NULL,
  verbose = TRUE,
  ...
)
```

## Arguments

- listOfFiles:

  Character vector of input audio file paths.

- beginTime:

  Start time for the extracted portion in seconds. Default 0 (beginning
  of signal). Note: uses `beginTime`/`endTime` (seconds) matching DSP
  function conventions, unlike
  [`read_audio()`](https://humlab-speech.github.io/superassp/reference/read_audio.md)
  which uses `begin`/`end`.

- endTime:

  The end time of the section of the sound files that should be analysed
  (in seconds). Use 0 for end of file.

- method:

  `"gci"` (default): IAIF in a two-period window around each glottal
  closure instant, as in the COVAREP analysis scripts. `"ola"`: IAIF in
  fixed 25 ms frames shifted by 5 ms, combined by overlap-add; needs no
  closure instants.

- order_vt:

  Integer. Vocal tract LPC order. `NULL` (default) uses COVAREP's
  `2 * round(fs/2000) + 4`.

- order_gl:

  Integer. Glottal source LPC order. `NULL` (default) uses COVAREP's
  `2 * round(fs/4000)`.

- leaky_coef:

  Numeric. Coefficient of the leaky integrator (lip radiation), strictly
  between 0 and 1. Default 0.99.

- hpfilt:

  Logical or integer. Number of times the high-pass filter is applied;
  `TRUE` = 1, `FALSE` = 0. Default `TRUE`.

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the count
  written. If `FALSE`, return an `AsspDataObj` (a list for several
  files). Default `FALSE`.

- explicitExt:

  Character. Output file extension. Default `"glf"`.

- outputDirectory:

  The directory where the output file should be stored. If not defined
  (NULL), the output is placed in the same folder as the media file.

- verbose:

  Logical. Show progress messages.

- ...:

  Currently unused.

## Value

If `toFile = FALSE`: an `AsspDataObj` with tracks

- `glottal_flow`:

  REAL64, glottal flow, n_samples x 1.

- `glottal_derivative`:

  REAL64, derivative of the glottal flow, n_samples x 1.

The sample rate of the object is the audio sample rate and
`start_time = beginTime`. For several files a list with one slot per
file; a file that fails gives a warning and a `NULL` slot. If
`toFile = TRUE`: the number of files written, invisibly.

## Details

Orders, leaky coefficient and high-pass count default to the values the
COVAREP scripts pass to `iaif_gci` (`p_vt = 2*round(fs/2000)+4`,
`p_gl = 2*round(fs/4000)`, `d = 0.99`, `hpfilt = 1`).

Polarity: as in the COVAREP scripts, the signal is multiplied by its
polarity (decided by RESKEW,
[`covarepr::cvp_polarity_reskew()`](https://humlab-speech.github.io/covarepr/reference/cvp_polarity_reskew.html))
before analysis, for both methods; with no decision the polarity is
taken as 1 with a warning. The `"gci"` method uses the same pipeline as
[`lst_covarep_gci_sedreams`](https://humlab-speech.github.io/superassp/reference/lst_covarep_gci_sedreams.md)
(voiced GCIs only). A signal with fewer than two usable GCIs (silence,
noise) is skipped with a warning.

## References

(Alku 1992)

## See also

[`lst_covarep_vq`](https://humlab-speech.github.io/superassp/reference/lst_covarep_vq.md)
for voice quality parameters,
[`trk_gfmiaif`](https://humlab-speech.github.io/superassp/reference/trk_gfmiaif.md)
for GFM-IAIF (LP-coefficient output)

## Examples

``` r
if (FALSE) { # \dontrun{
glottal <- trk_covarep_iaif("vowel.wav")
plot(glottal$glottal_flow, type = "l", ylab = "Glottal flow")

# Fixed frames, no closure instants
trk_covarep_iaif("vowel.wav", method = "ola")
} # }
```
