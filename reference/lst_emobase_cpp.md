# Compute emobase Features (C++ Implementation)

Runs the openSMILE emobase configuration through libopensmile on audio
decoded with av, at the file's own sampling rate.

## Usage

``` r
lst_emobase_cpp(file, beginTime = 0, endTime = 0, verbose = FALSE)
```

## Arguments

- file:

  Path to audio file

- beginTime:

  Start time in seconds (default: 0)

- endTime:

  End time in seconds (default: 0 = end of file)

- verbose:

  Print processing information (default: FALSE)

## Value

Named list with 988 emobase features
