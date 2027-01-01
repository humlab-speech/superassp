# openSMILE CLI reference values

Produced by `SMILExtract` (installed superassp 3.3.1, macOS arm64) on 2027-01-01.
openSMILE sources: `src/opensmile/` at superassp commit a6b9450c (last commit touching it).
Regenerate or verify with `generate.R` (see its header).

| input | md5 |
|---|---|
| inst/samples/sustained/a1.wav | c2afca3ef1496fa052874caa54f0b2bb |
| mono16k_2s.wav | d8c4dd82e2d1b601db88c178c83e764d |
| pcm24.wav | 5ded05a8c8564cf086c531baf684afd3 |
| stereo16k.wav | a2895e937a43698edab041f0dc74fa0a |
| float32.wav | c1c5a03dfa1f931cf92473a677c3ce58 |

The `*_long` cases use `mono16k_2s.wav` tiled five times (built at run time).
