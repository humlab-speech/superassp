# E1 whole-package gate results (branch covarepr-leverage, HEAD 5c684a85)

Machine: macOS 27.3.1 (build 26C91), arm64 (Apple Silicon), R 4.6.1, apple clang 21 (check says), gfortran 14.2.

## Summary

| Run | covarepr | Status | tests (FAIL/WARN/SKIP/PASS) | wall |
|---|---|---|---|---|
| 1 | 0.3.0 (fftw-3.3.8) | Status: OK (0E/0W/0N) | 0 / 10 / 31 / 6510 | 6m34s |
| 2 | 0.2.1 (be906d5, pocketfft; non-exact branch) | Status: OK (0E/0W/0N) | 0 / 10 / 34 / 6510 | 6m38s |
| 3 | hidden | Status: 1 ERROR (0W/0N) | 0 / 9 / 152 / 4432 | 5m27s |

No WARNING or NOTE in any run (the earlier "executable files" WARNING is gone).
`R CMD check` run 3 tests (incl. test-export-policy.R) pass; the single ERROR is a
vignette: `voice-quality.Rmd` fails with covarepr absent (see Finding 1).

## Finding 1 (NEW since 4f562d52; not fixed, verification task)

Run 3 "re-building of vignette outputs ... ERROR":
```
Quitting from voice-quality.Rmd:56-59 [unnamed-chunk-3]
! object 'wav' not found
 1. superassp::trk_creak_vat(wav, toFile = FALSE)
```
Cause: `wav` is defined only inside the chunk `eval = have_audio && have_covarepr`
(trk_covarep_iaif example); the later chunk `eval = have_audio` calls
`trk_creak_vat(wav, ...)`. With covarepr absent the first chunk is skipped, so `wav`
is undefined. Introduced by 10e3ebcd / ba304c85 (after 4f562d52). Fix: define `wav`
in the setup chunk (or in the creak chunk) under `have_audio`.

## Defect found and fixed

Finding 1 fixed in the vignette: `wav` now defined in the setup chunk of `vignettes/voice-quality.Rmd`
(only chunk affected; the other covarepr-gated chunks define nothing used elsewhere).
Re-run, hidden covarepr, full `R CMD check` on a rebuilt tarball: **Status: OK** (0E/0W/0N),
tests FAIL 0 / WARN 9 / SKIP 152 / PASS 4432, 5m20s. Vignette also renders with covarepr 0.3.0 visible
(`rmarkdown::render`, R_LIBS=lib030). Runs 1 and 2 were not repeated (vignette-only change).

## Method

Build (once; vignettes built; -O2 added to a copy of ~/.R/Makevars):
```
E=/private/tmp/claude-501/s/080675242331/scratchpad/e1
(cat ~/.R/Makevars; echo; for v in CFLAGS CXXFLAGS CXX11FLAGS CXX14FLAGS CXX17FLAGS CXX20FLAGS; do echo "$v += -O2"; done) > $E/Makevars
cd $E && R_MAKEVARS_USER=$E/Makevars R CMD build /Users/frkkan96/Documents/src/superassp-covarepr   # superassp_3.4.0.tar.gz
```
Runs 1/2: `R_LIBS=<scratchpad>/lib030` (resp. `lib021`) `_R_CHECK_FORCE_SUGGESTS_=false R CMD check --no-manual -o out030|out021 superassp_3.4.0.tar.gz`.
Verified beforehand with the same R_LIBS: `packageVersion("covarepr")` 0.3.0 / `cvp_numerics_info()$fft` "fftw-3.3.8"; 0.2.1 / "pocketfft".

Run 3 (hidden). covarepr 0.2.1 lives in the default library
`/Library/Frameworks/R.framework/Versions/4.6/Resources/library` (= .Library, which cannot be
removed from `.libPaths()`, and `R CMD check` runs tests with `--vanilla`, so profiles are ignored).
Nothing in the default library was touched. Instead a private R_HOME copy was made:
- `$E/farm/`: symlink to every entry of the default library except `covarepr` (415 of 416).
- `$E/rhome/`: symlinks to all of R's Resources entries except `bin`, `etc`, `library`; `bin` and `etc` copied
  with paths rewritten (sed) to `$E/rhome`; `rhome/library` -> `$E/farm`.
- Proof inside that R (`--vanilla`): `R.home()` = `$E/rhome`, `.libPaths()` = `$E/farm`,
  `requireNamespace("covarepr", quietly=TRUE)` = FALSE.
- Run: `R_LIBS= R_LIBS_USER= R_LIBS_SITE= $E/rhome/bin/R CMD check --no-manual -o outhid superassp_3.4.0.tar.gz`
- Tests in the hidden run skip the covarepr-dependent tests (SKIP 152 vs 31) and still pass (FAIL 0).

`_R_CHECK_FORCE_SUGGESTS_=false` used in all runs (some Suggests may be missing; check reported no
missing-Suggests problem). Vignettes: built at `R CMD build` and re-built by check (offline OK).

## document() gate
`Rscript -e 'devtools::document()'` -> only change was the roxygen version line in DESCRIPTION
(reverted). No other diff in man/ or NAMESPACE.

## Not run
Linux, Windows, Intel macOS, macOS other than 27.3.1/arm64, the deep fixtures tier
(COVAREPR_FIXTURES), CI, `--as-cran`, manual/PDF build.
