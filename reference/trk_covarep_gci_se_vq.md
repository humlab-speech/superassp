# Glottal closure instants by SE-VQ (Kane and Gobl) through covarepr

Detects glottal closure instants (GCIs) with COVAREP's `se_vq` (the
SE-VQ algorithm of the Voice Analysis Toolkit: LP residual,
mean-based-signal search intervals, dynamic programming over residual
peaks, optional creak post-processing) through the covarepr package; it
requires covarepr. Audio is read at full bit depth, channel 1, and is
not resampled or normalised.

## Usage

``` r
trk_covarep_gci_se_vq(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  minF = 50,
  maxF = 500,
  f0mean = NULL,
  use_creak = FALSE,
  toFile = FALSE,
  explicitExt = "gcv",
  outputDirectory = NULL,
  verbose = TRUE
)
```

## Arguments

- listOfFiles:

  Character vector of audio file paths. Any format supported by av is
  accepted; non-native inputs are transcoded automatically.

- beginTime:

  Start time for the extracted portion in seconds. Default: NULL
  (beginning of signal). Note: uses `beginTime`/`endTime` (seconds)
  matching DSP function conventions, unlike
  [`read_audio()`](https://humlab-speech.github.io/superassp/reference/read_audio.md)
  which uses `begin`/`end`.

- endTime:

  The end time of the section of the sound files that should be analysed
  (in seconds). Use 0 for end of file.

- minF, maxF:

  Numeric. F0 range of the SRH estimate that gives `F0mean`, in Hz.
  Defaults 50 and 500 (COVAREP's script values).

- f0mean:

  Numeric or `NULL`. Mean F0 in Hz for SE-VQ; `NULL` (default) estimates
  it from SRH as described above. A single value, used for every file.

- use_creak:

  Logical. If `TRUE`, feed a creak decision into the SE-VQ
  post-processing (see Details). Default `FALSE`.

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the number
  written invisibly. If `FALSE`, return an `AsspDataObj`. Default
  `FALSE`.

- explicitExt:

  Character. Output file extension. Default `"gcv"`.

- outputDirectory:

  The directory where the slice file should be stored. If not defiled
  (NULL), the sparse slice file will placed in the same folder as the
  media file.

- verbose:

  Logical. Show a progress bar (sequential path) or a progress-aware
  parallel apply (`pbapply`/`pbmcapply`, if installed).

## Value

If `toFile = FALSE`: an `AsspDataObj` with one track:

- `gci`:

  INT16, one value per audio sample: 1 at each detected GCI, 0 elsewhere
  (n_samples x 1).

Frame rate: the sample rate of the audio. The track holds one INT16
value per sample and is mostly zeros (about 88 KB per second of audio at
44.1 kHz in a file); use the `gci_sample` attribute when only the GCI
positions are needed. The object carries the 1-based sample indices of
the GCIs as the attribute `gci_sample` (they are the positions of the 1s
in the track), the number of GCIs as `n_gci` and the mean F0 used as
`F0mean`; these attributes are not written to a file, the track is. If
`toFile = TRUE`: the number of files written, invisibly. A file that
fails (a signal too short for the analysis, no voiced frames when
`f0mean` is `NULL`, digitally silent, no GCI found) gives a warning and
`NULL` (`FALSE` when writing); the batch continues.

## Details

The composition is the one MATLAB Voice Analysis Toolkit uses, and on
the Toolkit's own test recording it returns the same 430 GCIs sample for
sample:

1.  `F0mean`: the median of the voiced SRH F0 values
    ([`covarepr::cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.html),
    `minF`-`maxF`, 10 ms hop) with `minF < F0 < maxF`, unless `f0mean`
    is given. No polarity flip is applied.

2.  `covarepr::cvp_se_vq(x, fs, F0mean)`, which returns zero-based
    times, `(sample - 1) / fs`. The 1-based sample indices of the result
    are `round(t * fs) + 1`.

SE-VQ applies no voicing decision: it also places GCIs in unvoiced or
noisy stretches (on a noise signal with `f0mean` given it returns about
one GCI per period of `f0mean`). F0mean only sets the expected period.

This differs from
[`lst_covarep_gci_sedreams`](https://humlab-speech.github.io/superassp/reference/lst_covarep_gci_sedreams.md),
which uses the SEDREAMS detector, a different algorithm, with a polarity
decision and a voicing filter.

Differences from the removed `trk_gci_vat()`: there is no variable-F0
variant (`var_f0`) and no `F0max`/`F0min` argument (covarepr fixes
20-500 Hz), the LP residual is not returned (it can be computed with
[`covarepr::cvp_lpcresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_lpcresidual.html)),
and the mean-based signal is not exposed. On the Toolkit's test
recording covarepr is exact against the MATLAB toolkit where the port
was not (467 GCIs against MATLAB's 430). The result matches MATLAB
COVAREP in the committed golden fixtures; see
`tests/testthat/golden/covarep`.

With `use_creak = TRUE` the creak detector of covarepr
([`covarepr::cvp_detect_creaky_voice()`](https://humlab-speech.github.io/covarepr/reference/cvp_detect_creaky_voice.html),
run in pieces below 10000 samples as in
[`trk_covarep_creak`](https://humlab-speech.github.io/superassp/reference/trk_covarep_creak.md))
supplies a binary creak decision per sample (each 10 ms frame decision
held over the frame), and GCIs that fall in creaky stretches are removed
when the resonator output is weak there (COVAREP's
`GCI_creak_postproc`). That detector agrees with MATLAB only for signals
under 10000 samples (see
[`trk_covarep_creak`](https://humlab-speech.github.io/superassp/reference/trk_covarep_creak.md));
the option is checked against MATLAB on one short creaky signal only.

## References

Kane, J. and Gobl, C. (2013). Evaluation of glottal closure instant
detection in a range of voice qualities. *Speech Communication*, 55(2),
295-314.

## See also

[`trk_covarep_mdq`](https://humlab-speech.github.io/superassp/reference/trk_covarep_mdq.md),
[`lst_covarep_gci_sedreams`](https://humlab-speech.github.io/superassp/reference/lst_covarep_gci_sedreams.md)

## Examples

``` r
if (FALSE) { # \dontrun{
g <- trk_covarep_gci_se_vq(
  system.file("samples", "sustained", "a1.wav", package = "superassp"),
  toFile = FALSE
)
attr(g, "gci_sample")
} # }
```
