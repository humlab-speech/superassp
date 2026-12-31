# covarepr numerics baseline: 0.2.1 vs 0.3.0 (Task A1, 2026-12-31)

Platform: macOS 27.3.1 (Darwin 27.3.0), `uname -m` = arm64, R 4.6.1. Both builds `-O2` (user `~/.R/Makevars` plus `CFLAGS/CXXFLAGS/CXX17FLAGS=-O2`; no -O3/-march). Installed into scratch libraries, default library untouched. Tests run with `NOT_CRAN=true`.

## Source revisions (covarepr repo, read via `git archive`, never the dirty working tree)

| Label | sha | Notes |
|---|---|---|
| 0.3.0 | `d7f38881245aa5b7b321270e3fd2d97ffd7ce28c` ("release: covarepr 0.3.0") | DESCRIPTION 0.3.0 |
| 0.2.1 | `be906d534cc76df27abeb1fe345407d632218fb7` ("feat: vendor FFTW 3.3.8 scalar subset (not ...") | DESCRIPTION 0.2.1; last commit before the FFTW backend swap (`ba666da`) |

Deviations from the brief:
* `origin/main` is NOT 0.2.1 any more. It is `c86027da20e3fed1b5687e8df94bc57b597554ad` (0.3.0 plus two later commits: `c2a01a9` "final review wave (fdlibm twiddles off Apple, CI exact bounds, ...)", `c86027d` cran-comments). d7f3888 is an ancestor of `main`. Not tested here; Task A2 should consider re-checking against c86027d.
* The 0.2.1 that is installed in the default library reports `fft = "pocketfft"`, `libm = "fdlibm-5.3"` (build time 2026-12-30 07:45 UTC), i.e. between `d1eb36b` (fdlibm) and `ba666da` (FFTW). The nearest source with DESCRIPTION 0.2.1 and that numerics profile is be906d5, used as the 0.2.1 baseline. Namespace sizes: default-lib 340 objects vs be906d5 339 (one-object difference unexplained; commits between d1eb36b and be906d5 add FFTW vendoring, fdlibm csqrt/erfc).
* Every 0.2.1-era commit up to `fd6d5f8` carries version 0.2.1; DESCRIPTION is bumped to 0.3.0 only in `5b29e5e`. So "0.2.1" is not one fixed numerics point; be906d5 = pocketfft.

## `covarepr:::cvp_numerics_info()`

* 0.2.1 (be906d5, and the default-library copy): `$fft "pocketfft"`, `$libm "fdlibm-5.3"` (`git grep cvp_numerics_info be906d5` finds it in R/RcppExports.R and src/RcppExports.cpp, and it is already present in be906d5^).
* 0.3.0 (d7f3888): `$fft "fftw-3.3.8"`, `$libm "fdlibm-5.3"`.

## `cvp_exact_platform()` and CVP_EXACT (for Task A2)

`cvp_exact_platform` does not exist in the covarepr package namespace (not exported, not internal). It is a covarepr TEST helper only: `tests/testthat/helper-0-platform.R` (present in d7f3888; also in fd6d5f8..), sourced first. CVP_EXACT is read only by that helper; no R or C++ package code reads it. Source:

```r
cvp_exact_platform <- function() {
  if (!(Sys.info()[["sysname"]] == "Darwin" && R.version$arch == "aarch64")) return(FALSE)
  e <- Sys.getenv("CVP_EXACT", unset = NA)
  if (!is.na(e)) return(identical(e, "1"))
  interactive() || isTRUE(as.logical(Sys.getenv("NOT_CRAN", "false")))
}
```

Semantics: FALSE unless Darwin + aarch64. On that platform `CVP_EXACT=1` forces TRUE, any other set value (e.g. `0`) forces FALSE (so `CVP_EXACT=true` is FALSE); unset gives TRUE only when interactive or `NOT_CRAN` is true (CRAN macOS unmeasured). It does not look at `cvp_numerics_info()`: it relies on the installed covarepr being the FFTW build, so it would select the "exact" bounds on a pocketfft build under NOT_CRAN=true. covarepr's comment: on macOS arm64 FFTW twiddles equal Apple `__sincos_stret` and firls solves via Accelerate, measured on macOS 27.3; Linux/Windows "close but not exact". The tight vs earlier bound sets live in covarepr `tests/testthat/helper-bounds.R` (`parity_bounds`, `parity_exceptions`, `gci_exceptions`, switched by this function).

superassp tests do not read CVP_EXACT today. Task A2's own helper must therefore require Darwin + aarch64 AND `cvp_numerics_info()$fft` starting with "fftw" before honouring CVP_EXACT (0/1) on top; absence of `cvp_numerics_info` means not exact.

## superassp test results (17 covarep-mentioning files + test-export-policy.R)

pass/fail/skip are testthat expectation counts (`fail` = failed expectations, `skip` = skipped tests).

| File | 0.2.1 pass/fail/skip | 0.3.0 pass/fail/skip |
|---|---|---|
| test-covarep-iaif.R | 165/0/0 | 165/0/0 |
| test-covarep-vq.R | 151/0/0 | 151/0/0 |
| test-covarepr-golden.R | 918/0/0 | 918/0/0 |
| test-covarepr-loader.R | 54/0/0 | 54/0/0 |
| test-covarepr-wrappers.R | 50/0/0 | 50/0/0 |
| test-creak.R | 193/0/0 | 193/0/0 |
| test-env-te.R | 44/0/0 | 44/0/0 |
| test-formant-cgdzp.R | 286/0/0 | 286/0/0 |
| test-gci-sedreams.R | 78/0/0 | 78/0/0 |
| test-hmpd.R | 56/0/0 | 56/0/0 |
| test-peakslope.R | 149/0/0 | 149/0/0 |
| test-pitch-srh.R | 156/0/0 | 156/0/0 |
| test-polarity.R | 10/0/0 | 10/0/0 |
| test-smoke-lst.R | 26/0/0 | 26/0/0 |
| test-vad-drugman.R | 268/**2**/1 | 270/0/0 |
| test-vat-iaif.R | 7/0/0 (1 warning) | 7/0/0 (1 warning) |
| test-vq-gci.R | 281/**2**/2 | 283/0/0 |
| test-export-policy.R | 2/0/0 | 2/0/0 |

Totals: 0.2.1 = 2894 pass, 4 fail, 3 skip; 0.3.0 = 2898 pass, 0 fail, 0 skip.

## What changes between versions (the exceptions Task A2 targets)

Current exceptions in superassp (all keyed on version-agnostic code):
* H1H2 known miss on `a1_win_44k_16`: `vq_known_miss`, `vq_parity()`, `vq_skip_pending()` in `tests/testthat/helper-covarepr-vq.R`; used in `test-covarep-vq.R` (line 44-47) and `test-vq-gci.R` (lines 52, 74, ~195). Hard ceiling 2.5e-11.
* VAD: `test-vad-drugman.R` lines ~73-85: hard ceiling `3e-9` on parity misses plus a single pending `skip()`.

On 0.3.0 (exact platform, this machine): no exception is hit. H1H2 and all VAD outputs are within the default tolerance (rel 1e-10, abs 1e-12), so the known-miss branch, `vq_skip_pending` and the VAD skip never fire (0 skips). The exceptions are dead code here.

On be906d5 (0.2.1-era, pocketfft): they DO fire, and the ceilings are too tight:
* `test-vad-drugman.R`: `a1_8k vad_final` max |diff| 3.945e-9 and `a1_8k vad_sadjadi` 4.180e-9 (`vad_new` 1.396e-9 is under) > the 3e-9 ceiling (2 failed expectations) plus the pending skip. The 3e-9 ceiling (comment: measured 2.4e-9) therefore does not hold on this 0.2.1 build.
* `test-vq-gci.R`: `a1_win_44k_16 H1H2` max |diff| > 2.5e-11 ceiling (2 failed expectations, in the two tests that call `vq_parity`) plus 2 pending skips ("matches the MATLAB COVAREP pipeline (b)", "instant-level values match MATLAB get_vq_params (b, c)"). Measured max |diff| 2.588e-11 and 2.781e-11 (one per test that calls `vq_parity`) vs the 2.5e-11 ceiling.
* `test-covarep-vq.R` passes on both (no pending case triggered there).

Implication for Task A2's "0.2.1 old exceptions still pass" check: with be906d5 the existing ceilings (3e-9, 2.5e-11) fail. This conclusion is measured on be906d5 (pocketfft) only, not on 0.2.1 in general (default-library 0.2.1 was not run against these tests). The exceptions were evidently measured against 0.3.0-era or a different intermediate numerics. Either relax the non-exact-platform ceilings (e.g. 5e-9 and 3e-11; measured values above) or accept that pocketfft 0.2.1 builds are unsupported for these two cases.

## Reproduce

```sh
S=<scratch>; export R_MAKEVARS_USER=$S/Makevars   # copy of ~/.R/Makevars + -O2 lines
git -C ~/Documents/src/covarepr archive be906d5 | tar -x -C $S/src021   # 0.2.1
git -C ~/Documents/src/covarepr archive d7f3888 | tar -x -C $S/src030   # 0.3.0
R CMD INSTALL -l $S/lib021 $S/src021; R CMD INSTALL -l $S/lib030 $S/src030
R_LIBS=$S/lib0X0 NOT_CRAN=true Rscript run.R   # load_all, test_file per file
```
A custom `~/.R/Makevars` is needed on this machine (libc++ SDK header path); `R_MAKEVARS_USER` replaces it, so the new file must include its lines or `cmath` is not found.
