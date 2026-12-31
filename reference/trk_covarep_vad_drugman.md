# Detect voiced frames using Drugman's multi-branch VAD

Estimates per-frame speech activity as posterior probabilities using
three independent ANN classifiers (MFCC-based, Sadjadi pitch-related,
and CPP/SRH features) combined by geometric mean (Drugman et al. 2016) .
Suitable for pre-filtering frames before pitch or voice quality
analysis. The computation is done by the covarepr package (a port of
MATLAB COVAREP's `VAD_Drugman`); it requires covarepr. Audio is read at
full bit depth, channel 1.

## Usage

``` r
trk_covarep_vad_drugman(
  listOfFiles,
  beginTime = 0,
  endTime = 0,
  toFile = FALSE,
  explicitExt = "cvd",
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

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the number
  written invisibly. If `FALSE`, return an `AsspDataObj`. Default
  `FALSE`.

- explicitExt:

  Character. Output file extension. Default `"cvd"`.

- outputDirectory:

  The directory where the slice file should be stored. If not defiled
  (NULL), the sparse slice file will placed in the same folder as the
  media file.

- verbose:

  Logical. Show a progress bar (sequential path) or a progress-aware
  parallel apply (`pbapply`/`pbmcapply`, if installed).

## Value

If `toFile = FALSE`: an `AsspDataObj` with tracks:

- `vad_final`:

  REAL64, ensemble voicing posterior (geometric mean of three branches),
  0-1, n_frames x 1. Recommended for downstream use.

- `vad_mfcc`:

  REAL64, MFCC-branch posterior, 0-1, n_frames x 1.

- `vad_sadjadi`:

  REAL64, Sadjadi pitch-feature posterior, 0-1, n_frames x 1.

- `vad_new`:

  REAL64, CPP/SRH-feature posterior, 0-1, n_frames x 1.

Frame rate: 100 Hz (10 ms hop, covarepr's own frame grid; the frames are
not interpolated). The first frame is at `beginTime + t[1]` (about 0.015
s: the centre of the first 30 ms window), so `start_time` carries that
offset. The object also carries `origFreq`, the sample rate of the audio
file. If `toFile = TRUE`: the number of files written, invisibly. A file
that fails (unreadable, shorter than about 0.1 s, digitally silent)
gives a warning and `NULL` (`FALSE` when writing); the batch continues.

## Details

covarepr resamples to 16 kHz internally (no resampling is done here),
and the wrapper passes the signal to it at full amplitude (no
normalisation). A threshold of 0.5 on `vad_final` gives a reasonable
binary voiced/unvoiced decision; 0.7 is more conservative. The ANN
weights are those of COVAREP, bundled in covarepr. Signals shorter than
a few hundred samples (below one 30 ms frame, or too short for the CPP
feature) make covarepr error, so the file is skipped with a warning. A
digitally silent signal gives `NaN` posteriors in covarepr (as in
MATLAB); the file is then skipped with a warning.

## References

Drugman T, Stylianou Y, Kida Y, Akamine M (2016). “Voice Activity
Detection: Merging Source and Filter-based Information.” *IEEE Signal
Processing Letters*, **23**(2), 252–256.
[doi:10.1109/LSP.2015.2495219](https://doi.org/10.1109/LSP.2015.2495219)
. Multi-branch voice activity detection merging MFCC (filter) and
Sadjadi/SRH (source) features.

## Examples

``` r
if (FALSE) { # \dontrun{
trk_covarep_vad_drugman(
  system.file("samples", "sustained", "a1.wav", package = "superassp"),
  toFile = FALSE
)
} # }
```
