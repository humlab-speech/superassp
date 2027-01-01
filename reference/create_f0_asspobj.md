# Convert pitch tracking result to AsspDataObj

Convert pitch tracking result to AsspDataObj

## Usage

``` r
create_f0_asspobj(pitch_result, windowShift)
```

## Arguments

- pitch_result:

  List with `f0`, `sample_rate`, and `n_frames` fields.

- windowShift:

  Frame shift in milliseconds

## Value

AsspDataObj with f0 track
