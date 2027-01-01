# Convert CheapTrick result to AsspDataObj

Convert CheapTrick result to AsspDataObj

## Usage

``` r
create_spectrogram_asspobj(ct_result, windowShift)
```

## Arguments

- ct_result:

  List with `spectrogram`, `sample_rate`, `n_frames`, and `fft_size`
  fields.

- windowShift:

  Frame shift in milliseconds

## Value

AsspDataObj with 'sp' track (n_frames x fft_size/2+1 matrix)
