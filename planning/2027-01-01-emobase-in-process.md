# emobase In-Process Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `lst_emobase()` runs openSMILE through libopensmile (no `SMILExtract` process), with audio decoded by `av`.

**Architecture:** An external-source/external-sink copy of `emobase.conf`, driven through the SMILEapi C interface already used by GeMAPS, eGeMAPS and ComParE. R decodes with `av`, slices the time window by sample, and C++ converts to float exactly as openSMILE's own WAV reader does.

**Tech Stack:** Rcpp, openSMILE SMILEapi, `av`, testthat.

**Spec:** the assessment below.

## Assessment

### Verdict

Feasible, and exact. A scratchpad prototype (macOS arm64) gave names identical to the CLI and **988/988 values identical at `%e` precision** (all the ARFF file holds) for: 8, 16, 44.1 and 48 kHz mono; 44.1 kHz stereo; a 10 min file; digital silence; genuine 24-bit PCM.

### Why the earlier in-process attempt failed

The note in `list_cpp_opensmile_emobase_helper.R` blames `frameMode=full`. That is wrong. The external audio source has a fixed input buffer. A write larger than the buffer is rejected whole (`SMILE_NOT_WRITTEN`), the wrapper treats that as normal, openSMILE processes nothing, and the result is "callback not triggered". Sizing `blocksize` to the signal fixes it.

The existing `emobase_external.conf` is also not emobase (different MFCC count, `htkcompatible`, LPC/ZCR inputs, no intensity). Replace it; do not repair it.

### Pre-existing bugs found on the way

1. **`lst_GeMAPS`, `lst_eGeMAPS` and `lst_ComParE_2016` fail on audio longer than 4.4 s** (same cause; confirmed with a 10 s file). With the buffer sized to the signal, 4 s and 30 s inputs match the CLI on all 62 / 88 / 6373 values. Fixed in Task 2.
2. Those calls leave R's `LC_NUMERIC` at `en_US` instead of `C`. Fixed in Task 2.
3. `read_audio()` time windows are wrong whenever it falls back to `av` (flac, aiff, mp3, mp4, ogg, 24-bit WAV). A 1 to 2 s window of the ogg sample returns 22528 samples instead of about 44100. **Not in this plan**; affects every wrapper using that loader.
4. The three sets in item 1 use only the first channel of stereo input; openSMILE mixes down. **Not in this plan** (changes their results).

### What changes for users

| Case | Change |
|---|---|
| 16-bit input, whole file | none beyond full float precision instead of 7 digits |
| 24/32-bit input | no longer rounded to 16 bits first; values shift slightly and (24-bit) equal openSMILE's own |
| Windows on flac/mp3/ogg/aiff | become sample-exact |
| Signal shorter than one 40 ms frame | error instead of 988 `NA` |

### Gains

No child process, no temp WAV, no ARFF parsing, no executable shipped in `inst/`. Speed is about the same (10 min file: 4.3 s in-process, 5.3 s CLI).

### Risks

- **Windows.** The in-process path crashes the R process silently there (GeMAPS family, unresolved, tests skipped). The CLI path also fails there (exit 65535). So no working behaviour is lost, but the failure for emobase may change from an R error to a dead session. See Task 5.
- A native fault is no longer isolated in a child process.
- Ctrl-C is not honoured while `smile_run()` works.
- The whole file is decoded in memory, also for a short window.

### Decisions taken (change them before execution if you disagree)

- Full precision for >16-bit input (reference behaviour).
- Too-short input is an error.
- Time windows use the libassp rule, so WAV results do not move: first sample `ceiling(begin * sr)`, last `floor(end * sr)`, 0-based and inclusive.

## Global Constraints

- Faithfulness first: output must match openSMILE `SMILExtract` on the same samples.
- Audio is loaded with `av`.
- `lst_emobase()` signature, attributes and the 988 names do not change.
- `inst/opensmile/config/emobase/emobase.conf` stays byte-identical.
- No new dependencies. User-facing messages use `cli`.

## Review Focus

1. Audio longer than the input buffer: full result, never "callback not triggered" (Tasks 2, 3).
2. Signal under 40 ms: clear error, not an empty list (Task 3).
3. `beginTime` past the end, or `endTime <= beginTime`: clear error (Task 3).
4. Compressed or 24-bit input with a window: exact sample count (Task 3).
5. R session state after a call: `LC_NUMERIC` unchanged (Task 2).

---

### Task 1: Freeze CLI reference values

Must run before anything removes `SMILExtract`.

**Files:**
- Create: `tests/testthat/golden/emobase/{generate.R,PROVENANCE.md,*.wav,*.csv}`

**Interfaces:**
- Produces: one CSV per case, columns `name,value`, `value` the ARFF string unchanged. Cases: `a1` (package sample), `a1_1to2` (CLI run on a 16-bit WAV of 0-based samples 44100..88200), `stereo16k` (1 s), `pcm24` (1 s, non-zero low byte), and `gemaps_long`, `egemaps_long`, `compare_long` (a 2 s 16 kHz fixture tiled 5 times, run with the non-`_external` configs).

- [ ] **Step 1:** Write `generate.R`. It takes the binary from env `SMILEXTRACT`, writes the fixtures and CSVs, and supports `--check` (regenerate to a temp dir, compare), like `tests/testthat/golden/ssff/generate.R`.
- [ ] **Step 2:** Run it, then run it with `--check`. Expected: no differences; each CSV has 988, 62, 88 or 6373 rows.
- [ ] **Step 3:** Record openSMILE commit, platform and input md5s in `PROVENANCE.md`. Commit.

### Task 2: Size the input buffer and restore the locale

**Files:**
- Modify: `src/opensmile_wrapper.cpp:130-334`
- Modify: `inst/opensmile/config/{gemaps/v01b,egemaps/v02,compare16}/*_external.conf`
- Test: `tests/testthat/test-opensmile-long.R`

**Interfaces:**
- Produces: `static Rcpp::List run_smile(const void *data, int n_bytes, long n_samples, const std::string &config_file, const std::string &label, bool verbose, const std::string &sample_rate = "")`. It passes option `nsamples` (and `samplerate` when non-empty) to `smile_initialize`. `opensmile_extract_cpp()` keeps its signature and calls it.

- [ ] **Step 1: Failing tests**

```r
test_that("feature sets handle audio longer than 4.4 s", {
  for (case in c("gemaps_long", "egemaps_long", "compare_long")) {
    expect_golden(run_case(case), case)   # helper defined in this file
  }
})
test_that("openSMILE calls leave LC_NUMERIC alone", {
  before <- Sys.getlocale("LC_NUMERIC")
  lst_GeMAPS(system.file("samples", "sustained", "a1.wav", package = "superassp"))
  expect_identical(Sys.getlocale("LC_NUMERIC"), before)
})
```

`expect_golden(result, case)`: names identical; on macOS arm64 `sprintf("%e", value)` identical to `sprintf("%e", golden)`; elsewhere per-element relative difference below 1e-4 (unmeasured, tighten or widen from CI output). Put it in `tests/testthat/helper-opensmile-golden.R`. Skip Windows as the other openSMILE tests do.

- [ ] **Step 2:** Run. Expected: FAIL with "callback not triggered" and a locale mismatch.
- [ ] **Step 3:** In each of the three configs set `blocksize=\cm[nsamples{70000}:input buffer in samples]`.
- [ ] **Step 4:** Extract `run_smile()`. Save `setlocale(LC_NUMERIC, NULL)` before `smile_initialize` and restore it right after. `stop()` if the audio write does not return `SMILE_SUCCESS` (delete the "NOT_WRITTEN is normal" branch). Register `smile_set_log_callback` collecting error-level text, and append it to `stop()` messages.
- [ ] **Step 5:** `Rcpp::compileAttributes()`, test. Expected: PASS. Commit.

### Task 3: In-process emobase

**Files:**
- Overwrite: `inst/opensmile/config/emobase/emobase_external.conf`
- Modify: `src/opensmile_wrapper.cpp`, `R/list_cpp_opensmile_emobase_helper.R`
- Test: `tests/testthat/test-emobase.R` (replace the `system()` reference)

**Interfaces:**
- Consumes: `run_smile()`, `expect_golden()`.
- Produces: `Rcpp::List opensmile_emobase_cpp(Rcpp::IntegerVector samples, int channels, int sample_rate, std::string config_file, bool verbose = false)`, `samples` being interleaved s32 exactly as `av::read_audio_bin()` returns them. `lst_emobase_cpp(file, beginTime, endTime, verbose)` unchanged.

- [ ] **Step 1: Config.** Copy `emobase.conf` verbatim, then change only: instance `waveIn`/`cWaveSource` to `externalAudio`/`cExternalAudioSource`; its section to the block below; the final `\{../shared/standard_data_output.conf.inc}` to a `functionals` `cExternalSink` reading `func`.

```ini
[externalAudio:cExternalAudioSource]
writer.dmLevel=wave
sampleRate=\cm[samplerate{16000}:input rate]
channels=1
nBits=33
blocksize=\cm[nsamples{70000}:input buffer in samples]
fieldName=pcm
```

- [ ] **Step 2: Failing tests**

```r
test_that("lst_emobase matches SMILExtract", {
  for (case in c("a1", "stereo16k", "pcm24")) expect_golden(run_case(case), case)
  expect_golden(lst_emobase(a1, beginTime = 1, endTime = 2), "a1_1to2")
})
test_that("same samples in any container give the same values", {
  ref <- lst_emobase(a1)
  for (f in c("a2.flac","a3.au","a32b.wav","a4.aiff","a5.nist","a9.kay","a64b.wav"))
    expect_equal(lst_emobase(sample_file(f)), ref, info = f)
  win <- lst_emobase(a1, beginTime = 0.01234, endTime = 1.98765)
  for (f in c("a2.flac","a64b.wav","a4.aiff"))
    expect_equal(lst_emobase(sample_file(f), beginTime = 0.01234, endTime = 1.98765), win, info = f)
})
test_that("window rule equals libassp's on WAV", {
  for (w in list(c(1,2), c(0.01234,1.98765), c(0.5,0.6), c(1.00001,2.99999), c(1.5,0)))
    expect_identical(length(superassp:::.emobase_window(a1, w[1], w[2])$samples),
                     nrow(read_audio(a1, w[1], w[2])$audio))
})
test_that("unusable input fails clearly", {
  expect_error(lst_emobase(a1, beginTime = 100), "window")
  expect_error(lst_emobase(a1, beginTime = 2, endTime = 1), "window")
  expect_error(lst_emobase(a1, beginTime = 1, endTime = 1.02), "too short")
})
test_that("external config processes like emobase.conf", {
  body <- function(f) { x <- readLines(f, warn = FALSE, encoding = "latin1")
    x <- x[which(x == "[fr40:cFramer]"):grep("^Percentiles.iqr", x)]; x[nzchar(x)] }
  expect_identical(body(conf("emobase_external.conf")), body(conf("emobase.conf")))
})
```

- [ ] **Step 3:** Run. Expected: golden cases beyond 16-bit mono FAIL, `.emobase_window` not found.
- [ ] **Step 4: C++.** Convert per frame as `smilePcm_convertSamples` does, then call `run_smile()` with the float buffer:

```cpp
float t = 0.0f;
for (int c = 0; c < channels; c++) t += (float)(samples[i * channels + c] / 65536.0);
pcm[i] = (t / (float)channels) / 32767.0f;
```

`INT_MIN` is a valid sample here, not `NA`.

- [ ] **Step 5: R.** `.emobase_window(file, beginTime, endTime)` returns `list(samples, channels, sample_rate)`: decode the **whole** file with `av::read_audio_bin(file)` (no `start_time`/`end_time`; they are not sample-exact), then slice by the window rule. `lst_emobase_cpp()` calls `.warn_if_lossy_input()`, then this, then the C++. Abort with "window" when the slice is empty and "too short" when openSMILE emits nothing. Delete the binary lookup, temp files and ARFF parsing.
- [ ] **Step 6:** Run. Expected: PASS. `devtools::document()`. Commit.

### Task 4: Stop building SMILExtract

**Files:**
- Modify: `configure`, `configure.win`, `src/opensmile/CMakeLists.txt:132-134`, `.Rbuildignore`, `.gitignore`, `NEWS.md`, roxygen text in both emobase R files
- Delete: untracked `inst/opensmile/bin/`

- [ ] **Step 1:** Remove the `add_subdirectory(progsrc/smilextract)` block, the copy/chmod steps in both configure scripts, and the two ignore entries.
- [ ] **Step 2:** NEWS: the four user-visible changes above plus the long-file and locale fixes.
- [ ] **Step 3:** `rm -rf src/opensmile/.build_r inst/opensmile/bin && R CMD INSTALL .` then `devtools::test()`. Expected: installs; `system.file("opensmile","bin",package="superassp")` is `""`; no test failures.
- [ ] **Step 4:** `grep -rn "SMILExtract" R tests/testthat/*.R configure*` lists nothing that executes it (`golden/emobase/generate.R` is the exception). Commit.

### Task 5: Windows

- [ ] **Step 1:** Push the branch and read the `windows-latest` log. The emobase tests are skipped there; add a CI step that calls `lst_emobase()` in a subprocess with `SUPERASSP_OPENSMILE_TRACE=1`, so a crash is visible without killing the check.
- [ ] **Step 2:** If it works, remove the emobase `skip_on_os("windows")`. If it crashes, make `lst_emobase()` abort with a `cli` message on Windows and open an issue covering all four sets. One unverified lead: CRLF conversion of the `.conf` files at checkout.
