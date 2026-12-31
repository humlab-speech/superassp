# Plan rev. 3: use covarepr fully, delete what it makes superfluous

Date: 2026-12-30. Builds on `planning/2026-12-13-covarepr-migration.md` (rev. 2, executed on branch
`covarepr-migration`, HEAD `db5e9450`, not merged) and `planning/2026-12-13-covarepr-delta.md`.
Work continues on a new branch `covarepr-leverage` cut from `covarepr-migration`, so the migration can still be
reviewed and merged on its own.

## 1. What changed since rev. 2 (findings that reshape the plan)

| # | Finding | Evidence | Effect |
|---|---|---|---|
| F1 | covarepr **0.3.0 exists only locally** (branch `feat/bit-exact-numerics`, `d7f3888`, working tree has 4 uncommitted FFTW-patch edits). `origin/main` and the installed copy are 0.2.1. | `git branch -vv`, `packageVersion("covarepr")` | Every task must run against both 0.2.1 and 0.3.0. Install 0.3.0 from `git archive d7f3888` into a scratch library, never from the dirty tree. `DESCRIPTION` stays `(>= 0.1.0)` until the owner pushes and tags 0.3.0. |
| F2 | 0.3.0 reaches bit-identity with MATLAB on **Apple arm64 only** (141 of 178 gate rows exactly equal, 0 outside tolerance). Linux and Windows are unmeasured. | `NEWS.md`, `docs/wrapper-reply-2026-12-30.md` | Owner questions (a) H1H2 and (b) VAD bounds are answered: on exact platforms delete the exceptions; elsewhere keep them. Tests gate on a platform check, not on version. |
| F3 | `cvp_mcep_te()` has been exported since 0.1.0; 0.3.0 adds `cvp_hspec2spec/hspec2fwcep/fwcep2hspec`. | covarepr NEWS | Owner question (c) is moot. `trk_covarep_env_te` can reach COVAREP's full chain on pushed code (`cvp_sin_analysis(frames_keepspec = TRUE)` then `cvp_mcep_te`). |
| F4 | covarepr's own plan says `gfmiaif` and the `vat_*` family "are not COVAREP code ... they stay in superassp". `gfmiaif` is Perrotin and McLoughlin (2019), ported here from Python. | `covarepr/docs/superpowers/plans/2026-12-13-covarepr-expansion.md` §1, D8 | **D9 (add `gfmiaif` to covarepr) conflicts with covarepr's scope.** Task G leaves the critical path; see D11. |
| F5 | The VAT family is Kane's Voice Analysis Toolkit, a separate MATLAB reference with its own golden (`tests/testthat/golden/voiceanalysis/a1.rds`, MATLAB VAT output: f0, VUV, creak, GCI, res, MBS, NAQ, QOQ, H1H2, HRF, PSP, mdq, g_iaif). Its tests are loose (correlation > 0.85, median error < 5 Hz). | `test-vat-internal-golden-a1.R` | covarepr covers the same algorithms with tight MATLAB-COVAREP parity, but "same algorithm" is not "same output". **Delete only after measuring** covarepr against the VAT golden (Task B1). |
| F6 | The VAT family is 8 exported functions: `trk_creak_vat`, `trk_gci_vat`, `trk_iaif_vat`, `trk_mdq_vat`, `trk_peakslope_vat`, `trk_pitch_vat`, `lst_vq_vat`, `lst_lf_vat_synthesis`. Behind them: about 1,075 lines of `R/vat_internal_*.R`, about 2,450 lines of `src/vat_*.cpp/.h`, 6 wrapper files, 21 `test-vat-*.R` files (832 lines), a 2.8 MB golden and `creak_ann.rds`. | file survey | This is the "superfluous code". Only `lst_lf_vat_synthesis` (LF pulse synthesis) has no covarepr counterpart. |
| F7 | Two VAT exports have no replacement wrapper yet: MDQ (`cvp_mdq`) and SE-VQ GCI (`cvp_se_vq`). | covarepr exports | Two small new wrappers (Task B2) are needed before deletion. |
| F8 | Final-review minors were declined last run: three wrappers hand-roll their batch loop, `trk_covarep_vq_gci` returns paths while the other `trk_*` return counts, `nativeFiletypes` differ, 7 of 12 wrappers have no "covarepr missing" test, two golden `.dat` files trip the R CMD check "executable files" warning. | final-review report | Task C closes them. |

## 2. Decisions

Defaults apply unless the owner overrides. None blocks Tasks A and C.

* **D10 VAT family: delete, no shims.** The migration is unreleased (3.4.0), and `trk_pitch_pyin` was removed the same way. NEWS gets an old-to-new table. Gate: Task B1 verdict per function. A function whose covarepr counterpart is less faithful to MATLAB-VAT than the port is **kept** and listed.
* **D11 `gfmiaif`: keep in superassp** (default), because covarepr's scope excludes it and its reference is Python, not MATLAB COVAREP. D9 stays available: if the owner still wants it in covarepr, Task G is a separate repo plan and needs a MATLAB reference (Perrotin's GFM-IAIF code). Open sub-question: what does `test-gfmiaif.R` compare against today?
* **D12 Keep superassp's MATLAB goldens.** wrapper == `cvp_*` call (exact) plus covarepr == MATLAB would imply wrapper == MATLAB, but the goldens are the only end-to-end evidence for the wrapper layer (loader window, polarity, `gci/fs`, units). They found the loader off-by-one. Cost of keeping: 3.6 MB.
* **D13 New exposures: only what deletion needs** (`trk_covarep_mdq`, `trk_covarep_gci_se_vq`). Optional, off by default: `trk_covarep_features` (whole `COVAREP_feature_extraction` matrix at 10 ms via `cvp_covarep_feature_extraction`), `trk_mvf` (`cvp_maximum_voiced_frequency`). EGG functions (`oq_egg`, `decom`, `peakdet`) belong to the planned eggstract package, not here.
* **D14 `lst_lf_vat_synthesis`: keep** with its small C++ (`vat_lf.cpp`, `.vat_rd2r`, `.vat_lf_cont`). No covarepr replacement, so it is not superfluous.
* **D15 `trk_covarep_vq_gci` returns a count for `toFile = TRUE`**, like the other `trk_*` wrappers (`lst_*` keep returning JSTF paths).
* **D2 unchanged:** covarepr stays in Suggests; relicense to GPL (>= 3) in the release that moves it to Imports. covarepr is still GitHub-only, so Imports would make every install fetch and compile it.
* **Owner-only side effects (not done by this plan):** pushing or tagging covarepr 0.3.0; merging `covarepr-migration`.

## 3. Tasks

Run sequentially, subagent-driven, as before. Each task ends with a commit; no hand-edits of generated files; revert roxygen version bumps.

### Phase A: absorb covarepr 0.3.0

- [ ] **A1 Baseline on both versions.** Install covarepr 0.2.1 (`origin/main`) and 0.3.0 (`git archive d7f3888`) into two scratch libraries with `-O2`. Run the covarepr-related tests against each. Record in `tools/covarepr_migration/NUMERICS_NOTES.md`: which expectations change, `covarepr:::cvp_numerics_info()` for each, and the commit shas. No code changes.
- [ ] **A2 Platform gate and exception removal.** Add `.cvp_exact_platform()` to the test helpers: Darwin and aarch64, `cvp_numerics_info()$fft` starts with `fftw`, honouring `CVP_EXACT=0/1` as covarepr does. Absence of `cvp_numerics_info` (0.2.1) means not exact. On exact platforms: delete the H1H2 known-miss and `vq_skip_pending` (`helper-covarepr-vq.R`, `test-covarep-vq.R`, `test-vq-gci.R`), delete the VAD 3e-9 ceiling and skip (`test-vad-drugman.R`), and tighten parity bounds to covarepr 0.3.0's (copy its updated helpers, record the sha). On other platforms keep the current exceptions. Verify on 0.3.0 (tight bounds pass) and 0.2.1 (old exceptions still pass).
- [ ] **A3 `trk_covarep_env_te` to the real chain.** Replace the per-frame substitute with `cvp_sin_analysis(frames_keepspec = TRUE)` then `cvp_mcep_te`. Extend `generate.m` and `generate.R` with a MATLAB golden of COVAREP's chain on the existing cases; decide the output tracks (mcep, optionally the envelope `E`) from covarepr's Rd and the golden. Remove the "not COVAREP's MCEP chain" caveat from docs, NEWS and `PROVENANCE.md` line 72. Test with `expect_parity` against the golden and exact equality with a direct call. Breaking vs 3.4.0-as-branch, fine because unreleased.
- [ ] **A4 Delta report v2.** Re-run `tools/covarepr_migration/delta_report.R` metrics and timing against 0.3.0 (the driver exists). covarepr 0.2 and 0.3 made `env_te`, `mcep_te`, `peakslope`, `mdq` and HMPD compression faster, so the "500 s HMPD" and "19 s env_te" claims need re-measuring. Record the thread setting (`covarepr.threads`, default 2) and state it in the report; no wrapper changes. Update the NEWS headline numbers only from the new report.

### Phase B: replace the VAT family

- [ ] **B1 Equivalence study (gate for B3).** Script `tools/covarepr_migration/vat_equivalence.R`. For each pair below, compare (1) the VAT port, (2) covarepr, each against the MATLAB-VAT golden `a1.rds` (16 kHz), plus (3) VAT port vs covarepr on the 9 COVAREP goldens (other rates):

  | VAT export | covarepr route | Golden quantities |
  |---|---|---|
  | `trk_pitch_vat` | `cvp_pitch_srh` | f0, VUV, SRHVal |
  | `trk_creak_vat` | `cvp_detect_creaky_voice` | creak_post, creak_dec |
  | `trk_gci_vat` | `cvp_se_vq` (fixed and variable F0 if available) | GCI, GCI_varF0, res, MBS |
  | `trk_iaif_vat` | `cvp_iaif_gci` | g_iaif |
  | `lst_vq_vat` | `cvp_get_vq_params` | NAQ, QOQ, H1H2, HRF, PSP |
  | `trk_peakslope_vat` | `cvp_peakslope` | ps |
  | `trk_mdq_vat` | `cvp_mdq` | mdq |

  Verdict rule per row: covarepr is **at least as close to MATLAB-VAT as the port** on every quantity (GCI by count and median timing error), or the gap is explained by a documented covarepr quirk. Output `planning/2026-12-30-vat-equivalence.md` with a delete/keep verdict per function. No code removed in this task.
- [ ] **B2 Two replacement wrappers.** `trk_covarep_mdq` (`R/ssff_cpp_covarep_mdq.R`; `cvp_lpcresidual`, GCIs from the shared `.cvp_gci_pipeline`, `cvp_mdq`) and `trk_covarep_gci_se_vq` (`cvp_se_vq`, F0mean from SRH, optional creak input). Same conventions as the other wrappers (up-front validation, NULL slots, count on `toFile`, `.require_covarepr()`, goldens via MATLAB where COVAREP has the function, exact equality with a direct call). Output shapes follow `trk_mdq_vat` and `trk_gci_vat` where sensible, so the NEWS table is short.
- [ ] **B3 Delete what B1 cleared.** Per cleared function, with the Task 11 discipline (grep evidence for every symbol across `R src tests inst vignettes`, zero readers, regenerate with `Rcpp::compileAttributes()`, `clean_dll`, `load_all`, `document`):
  * `R/ssff_voiceanalysis_*.R`, `R/list_voiceanalysis_vq.R`, matching `R/vat_internal_*.R`, `src/vat_*.cpp/.h` and their `Makevars`, `Makevars.in`, `superassp_init.c` entries (hand-maintained; edit both Makevars files identically);
  * `test-vat-*.R`, `golden/voiceanalysis/`, `inst/extdata/creak_ann.rds` if nothing else reads it;
  * keep the pieces D14 needs (`vat_lf.cpp`, `.vat_rd2r`, `.vat_lf_cont`) and anything `voxit_dsp.cpp` or another reader still uses (grep decides);
  * docs: rewrite `vignettes/voice-quality.Rmd` (it presents `trk_creak_vat` and `trk_gci_vat`), `_pkgdown.yml`, `CLAUDE.md` file-organisation list, `inst/devdocs/PKGDOWN_FUNCTION_GROUPING.md` (still says "Python"), README if it lists them;
  * NEWS: removed functions with an old-to-new table and the B1 numbers.
  Full `devtools::test()` must show 0 new failures.

### Phase C: convergence and cleanup (closes the final-review minors)

- [ ] **C1 One batch path.** Move `trk_pitch_srh`, `trk_covarep_iaif` and `trk_covarep_vq_gci` onto `.cvp_trk_batch`; fix its documented signature (`analyse(w, file, begin)`); D15 return value; harmonise `nativeFiletypes` (all wrappers use the same loader); move `env_te`-style direct calls through `.cvp_call`. Outputs byte-identical: existing exact-equality tests must stay green unchanged.
- [ ] **C2 Missing-covarepr test once.** One loop test that mocks `covarepr_available()` to FALSE and asserts every migrated export aborts with the install hint, replacing the per-wrapper mocks and covering the 7 untested ones. Same loop asserts each export is in the export policy regex.
- [ ] **C3 Check-clean.** Store the two flagged fixtures (`creak_pp`, `hmpd_f0s`) so `R CMD check` stops flagging "executable files" (try `.rds`; update `generate.R`, manifests, `PROVENANCE.md`; md5 of the decoded values unchanged); fix roxygen `[-1, 1]` link (`covarepr_helpers.R:49,154`); `.Rbuildignore` coverage for `planning/` if shipped.
- [ ] **C4 Doc truth.** `inst/VENDORED_SOURCES.md`, CLAUDE.md (COVAREP no longer "bundled"; covarepr + thin wrappers; test-diet rationale D12), `covarepr_helpers.R` comments.

### Phase D: optional exposures (only if the owner opts in under D13)

- [ ] **D1 `trk_covarep_features`**: wrapper over `cvp_covarep_feature_extraction` (HMPD randomness uses R's RNG, so seed handling and a replayed-draw golden as in HMPD).
- [ ] **D2 `trk_mvf`**: wrapper over `cvp_maximum_voiced_frequency` (5 variants as tracks; F0 from SRH; error handling for F0 < 11 Hz).

### Phase E: verification and release notes

- [ ] **E1 Whole-package gate.** `devtools::check()` with covarepr 0.2.1 and with 0.3.0 installed, then with covarepr hidden: 0 errors, no new warnings or notes, export-policy test green. Report what was **not** run (Linux and Windows, Intel macOS, macOS other than 27.3). `graphify update .`.
- [ ] **E2 Release text.** Fold everything into the unreleased 3.4.0 NEWS: removed VAT functions (table), A3 `env_te` change, B2 new functions, delta v2 numbers with their caveats. If the owner pushes covarepr 0.3.0 first, raise the minimum to `covarepr (>= 0.3.0)` in `DESCRIPTION` and in `.require_covarepr()`; otherwise leave `>= 0.1.0`. Refresh memory.
- [ ] **E3 Final whole-branch review** on the most capable model, one fix wave, then `finishing-a-development-branch`. No merge or push without the owner.

## 4. Order and dependencies

Implementers run one at a time: A1, A2, A3, B1, B2, B3, C1, C2, C3, C4, (D), A4, E1, E2, E3. A4 sits late so its numbers describe the final code. B3 waits for B1's verdicts. D waits for the owner.

## 5. Expected effect

* Removed: 8 exports minus `lst_lf_vat_synthesis` (7 functions), about 3,500 lines of VAT R and C++ minus the LF part, 21 test files, 2.8 MB golden. Measured exactly in B3's report.
* Fidelity: every COVAREP-derived output of superassp comes from one MATLAB-verified implementation; `env_te` reaches the full chain.
* Added: 2 wrappers (4 if D13 opts in), one MATLAB golden for the MCEP chain.

## 6. Risks

* VAT port and covarepr may differ on MATLAB-VAT in places (B1 decides; a keep verdict is a valid outcome and shrinks B3).
* Tight Apple-arm64 bounds are brittle across macOS versions; gate as covarepr does and keep `CVP_EXACT=0` escape.
* 0.3.0 is unpushed: CI installing from GitHub gets 0.2.1 until the owner pushes, so CI exercises the loose path only.
* A3 needs a MATLAB run for the chain golden; MATLAB works locally (Task 0 spike).
