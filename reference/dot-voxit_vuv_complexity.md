# Syllable and phrase complexity of a VUV sequence

Port of Voxit's `ComplexitySyllables` and `ComplexityPhrases`
(voxitAnalysis.m): voiced runs shorter than 0.4 s are syllables, with
longer unvoiced gaps between them shortened to 0.4 s; phrases join
voiced runs separated by less than 0.4 s. Both are LZ76-complexities of
the resulting sequences, which depend on the frame period `ts` (Voxit: 5
ms).

## Usage

``` r
.voxit_vuv_complexity(vuv, ts)
```
