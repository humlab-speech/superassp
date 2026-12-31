# SEDREAMS Glottal Closure Instant Detection

Detects glottal closure instants (GCIs) using SEDREAMS algorithm.
Returns event times (GCI instants), not a regular frame grid.

## Usage

``` r
lst_covarep_gci_sedreams(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  f0mean = NULL,
  polarity = NULL,
  voiced_only = TRUE,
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

- f0mean:

  Estimated mean F0 in Hz (scalar or one per file). If NULL, the median
  F0 of the voiced SRH frames.

- polarity:

  Signal polarity (1 or -1; scalar or one per file). If NULL, detected
  with RESKEW.

- voiced_only:

  Drop GCIs that fall in unvoiced frames (default TRUE, as in the
  COVAREP script).

- return_jstf:

  Logical. Return JsonTrackObj instead of data.frame? Default FALSE.
  This function has no `toFile` argument; the object is returned (not
  written).

- verbose:

  Show progress messages (default: TRUE)

## Value

Data frame with columns:

- `file`: Input file path, as given in `listOfFiles`

- `n_gcis`: Number of detected GCIs

- `gci_times`: List column of numeric vectors: GCI times in seconds,
  `gci / fs` with `gci` the 1-based sample index (COVAREP convention:
  the first sample is at 1/fs), relative to the start of the analysed
  window. The previous implementation used (gci - 1) / fs.

## Details

Runs the COVAREP-script pipeline on the covarepr port of SEDREAMS (Ney
and Kneser 2002) (`gci_sedreams`): polarity (RESKEW, unless `polarity`
is given) is applied to the signal; F0 is tracked with SRH (50-500 Hz,
10 ms); `f0mean` defaults to the median F0 of voiced frames; GCIs are
rounded to samples, those below sample 1 or non-finite are dropped, and
(`voiced_only = TRUE`) so are those falling in unvoiced frames (VUV
interpolated to the sample grid, \< 0.5); the rest are made unique and
sorted.

Corrected: signal polarity; GCIs at or before the window start; GCIs in
unvoiced regions; duplicated or time-reordered GCIs (a warning is given
when covarepr returns them out of order). Not corrected: octave errors
of the F0 estimate (supply `f0mean` to override), and rounding noise on
near-flat input.

Audio is read at full bit depth, channel 1. `gci_times` are in seconds
relative to the start of the analysed window (`beginTime`). Silent or
unvoiced input gives `n_gcis = 0` and a warning; a file that fails to
load does not stop the batch (warning, `n_gcis = 0`).

**Downstream workflow**:

1.  `lst_covarep_gci_sedreams()` detect GCIs

2.  [`trk_covarep_vq_gci()`](https://humlab-speech.github.io/superassp/reference/trk_covarep_vq_gci.md)
    voice quality per GCI

3.  [`lst_covarep_vq()`](https://humlab-speech.github.io/superassp/reference/lst_covarep_vq.md)
    summarize to scalars

## References

Ney H, Kneser R (2002). “Speech recognition using continuous-space
embeddings.” *IEEE Signal Processing Magazine*, **19**(1), 33–42. Signal
processing foundations for GCI detection and SEDREAMS algorithm.

## Examples

``` r
if (FALSE) { # \dontrun{
# Single file
gcis <- lst_covarep_gci_sedreams("speech.wav")

# Batch process
files <- c("file1.wav", "file2.wav")
results <- lst_covarep_gci_sedreams(files)

# View results
results$gci_times[[1]]  # GCI times for first file (in seconds)

# Chain with voice quality analysis
vq <- trk_covarep_vq_gci("speech.wav", gci_times = gcis$gci_times[[1]])
} # }
```
