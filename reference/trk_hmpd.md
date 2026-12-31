# Extract harmonic model phase distortion features (HMPD): F0, AE, PDM, PDD

Returns the F0 contour, the amplitude envelope (AE), the phase
distortion mean (PDM) and the phase distortion deviation (PDD) per frame
using the HMPD vocoder analysis (Degottex et al. 2014) . Suitable for
voice quality characterization and vocoder-based resynthesis. The
computation is done by the covarepr package (a port of MATLAB COVAREP's
`hmpd_analysis`); it requires covarepr. Audio is read at full bit depth,
channel 1.

## Usage

``` r
trk_hmpd(
  listOfFiles,
  f0s = NULL,
  beginTime = 0,
  endTime = 0,
  f0min = 60,
  f0max = 440,
  toFile = FALSE,
  explicitExt = "hpd",
  outputDirectory = NULL,
  verbose = TRUE,
  options = list(),
  seed = NULL
)
```

## Arguments

- listOfFiles:

  Character vector of audio file paths. Any format supported by av is
  accepted; non-native inputs are transcoded automatically.

- f0s:

  Optional numeric matrix with at least 2 columns (time in seconds from
  the start of the analysed window, F0 in Hz, 0 for unvoiced), used for
  every file. If `NULL` (default), F0 is estimated by covarepr (SRH).

- beginTime:

  Start time for the extracted portion in seconds. Default: NULL
  (beginning of signal). Note: uses `beginTime`/`endTime` (seconds)
  matching DSP function conventions, unlike
  [`read_audio()`](https://humlab-speech.github.io/superassp/reference/read_audio.md)
  which uses `begin`/`end`.

- endTime:

  The end time of the section of the sound files that should be analysed
  (in seconds). Use 0 for end of file.

- f0min, f0max:

  Numeric. F0 search range in Hz (also used by the SRH estimate when
  `f0s` is `NULL`). Defaults 60 and 440.

- toFile:

  Logical. If `TRUE`, write SSFF output files and return the number
  written invisibly. If `FALSE`, return an `AsspDataObj`. Default
  `FALSE`.

- explicitExt:

  Character. Output file extension. Default `"hpd"`.

- outputDirectory:

  The directory where the slice file should be stored. If not defiled
  (NULL), the sparse slice file will placed in the same folder as the
  media file.

- verbose:

  Logical. Show a progress bar (sequential path) or a progress-aware
  parallel apply (`pbapply`/`pbmcapply`, if installed).

- options:

  Named list overriding entries of
  [`covarepr::cvp_hmpd_options()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_options.html)
  (applied after `f0min`/`f0max` and the script defaults above).

- seed:

  `NULL` (default, unseeded) or a number. A number makes the random
  phases reproducible: `set.seed(seed)` is called before each file's
  analysis and `.Random.seed` restored afterwards.

## Value

If `toFile = FALSE`: an `AsspDataObj` with tracks:

- `f0`:

  REAL64, F0 in Hz (0 where unvoiced), n_frames x 1.

- `ae`:

  REAL64, amplitude envelope (cepstrally coded), n_frames x 40.

- `pdm`:

  REAL64, phase distortion mean (log-harmonic scale), radians, n_frames
  x 25.

- `pdd`:

  REAL64, phase distortion deviation; larger values mean more noise-like
  phase scatter, n_frames x 13.

Frame rate: 200 Hz (covarepr's regular 5 ms grid; the frames are not
interpolated). The first frame is at `beginTime` plus covarepr's first
frame time, so `start_time` carries that offset. The object also carries
`origFreq`, the sample rate of the audio file. If `toFile = TRUE`: the
number of files written, invisibly. A file that fails gives a warning
and `NULL` (`FALSE` when writing); the batch continues.

## Details

HMPD fits harmonic sinusoids (adaptive least squares, four analysis
instants per period), then encodes the amplitude envelope, the phase
distortion mean and its deviation on a regular 5 ms grid. Without `f0s`,
covarepr estimates F0 with SRH (50-500 Hz search limited by
`f0min`/`f0max`, 5 ms hop) on the signal as read; the wrapper does *not*
correct polarity (neither does COVAREP's `hmpd_analysis`), applies no
resampling and no amplitude normalisation.

The default options are those of COVAREP's feature-extraction script
(the ones the golden MATLAB comparison uses): cepstral amplitude coding
(`amp_enc_method = 2`, `amp_log`, `amp_order = 39`, 40 AE columns),
log-harmonic PDM (`pdm_order = 24`, 25 columns) and PDD
(`pdd_order = 12`, 13 columns). The previous implementation gave 25 AE
columns. Any entry of
[`covarepr::cvp_hmpd_options()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_options.html)
can be changed with `options`.

The phase features draw random phases for harmonics without data (R's
generator, as MATLAB draws with `rand`); results therefore differ
between runs unless `seed` is given. A `seed` is applied around each
file's analysis and the caller's random stream is restored afterwards.
Matching MATLAB numerically needs MATLAB's recorded draws, which is only
possible inside covarepr's own tests. PDD in the first and last few
frames is ill-conditioned (QUIRKS M5.3 of covarepr) and is not
reproducible against MATLAB.

Signals too short for the smoothing filters (roughly 0.15 s of voiced
speech or less; COVAREP's feature-extraction script needs about 0.75 s,
`hmpd_analysis` itself less) or without a voiced segment make covarepr
error: the file gets a warning and a `NULL` slot.

## References

Degottex G, Kane J, Drugman T, Raitio T, Scherer S (2014). “COVAREP: a
collaborative voice analysis repository for speech technologies.” In
*Proceedings of the 2014 IEEE International Conference on Acoustics,
Speech and Signal Processing (ICASSP)*, 960–964.
[doi:10.1109/ICASSP.2014.6853739](https://doi.org/10.1109/ICASSP.2014.6853739)
. Open-source toolkit for voice analysis including HMPD, GCI detection,
formants, pitch, and voice quality measures,
<https://github.com/covarep/covarep>.

## Examples

``` r
if (FALSE) { # \dontrun{
hmpd <- trk_hmpd("speech.wav", seed = 1)
} # }
```
