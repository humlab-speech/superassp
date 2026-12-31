# Provenance of the MATLAB COVAREP golden fixtures (tests/testthat/golden/covarep).
# These tests need neither MATLAB nor covarepr: they check that the committed bytes are
# the bytes generate.R recorded, that each manifest points at the input it was run on, and
# that superassp's own loader decodes that input to what MATLAB's audioread() returned.

golden_root <- function() test_path("golden", "covarep")
golden_cases <- function() {
  d <- list.dirs(golden_root(), recursive = FALSE, full.names = FALSE)
  setdiff(d[file.exists(file.path(golden_root(), d, "manifest.json"))], "rnglog")
}
golden_source <- function(m) {
  f <- m$source$file
  if (isTRUE(m$source$synth)) return(file.path(golden_root(), "cases", basename(f)))
  p <- test_path("..", "..", f)
  if (file.exists(p)) return(p)
  system.file(sub("^inst/", "", f), package = "superassp")
}

test_that("golden fixtures cover the required cases", {
  cases <- golden_cases()
  expect_gte(length(cases), 8L)
  ms <- lapply(cases, function(id) jsonlite::read_json(file.path(golden_root(), id, "manifest.json")))
  fs <- vapply(ms, function(m) m$source$fs, numeric(1))
  bits <- vapply(ms, function(m) m$source$bits, numeric(1))
  expect_true(all(c(8000, 12000, 16000, 22050, 44100) %in% fs))
  expect_true(all(c(16, 24, 32) %in% bits))
  expect_true(any(vapply(ms, function(m) m$source$channels, numeric(1)) == 2))
  expect_true(any(vapply(ms, function(m) m$source$begin > 0, logical(1))))              # windowed read
  expect_true(any(vapply(ms, function(m) m$source$fs == 8000 && m$params$n < 10000, logical(1))))  # creak parity case
  expect_true("noise_16k" %in% cases)
  expect_true("vowel_16k" %in% cases)
  total <- sum(file.size(list.files(golden_root(), recursive = TRUE, full.names = TRUE)))
  expect_lt(total, 3.05e6)
})

test_that("every array matches the md5 and shape recorded in its manifest", {
  for (id in golden_cases()) {
    m <- jsonlite::read_json(file.path(golden_root(), id, "manifest.json"))
    expect_match(m$matlab, "R20")
    expect_match(m$covarep_pinned, "^5a2be5d$")
    expect_match(m$covarep_checkout, "^[0-9a-f]{40}$")
    expect_match(m$covarepr, "^[0-9a-f]{40}$")
    for (nm in names(m$arrays)) {
      a <- m$arrays[[nm]]
      f <- file.path(golden_root(), id, a$file)
      expect_true(file.exists(f), info = paste(id, nm))
      n <- prod(as.numeric(unlist(a$shape)))
      if (identical(a$container, "rds")) {
        # md5 is of the decoded little-endian float64 bytes (= MATLAB's original .dat)
        v <- readRDS(f)
        expect_type(v, "double")
        expect_length(v, n)
        tmp <- withr::local_tempfile()
        writeBin(v, tmp, size = 8L, endian = "little")
        expect_identical(unname(tools::md5sum(tmp)), a$md5, info = paste(id, nm))
      } else {
        expect_identical(unname(tools::md5sum(f)), a$md5, info = paste(id, nm))
        expect_identical(file.size(f), n * 8, info = paste(id, nm))
      }
    }
    unlisted <- setdiff(list.files(file.path(golden_root(), id), pattern = "\\.(dat|rds)$"),
                        vapply(m$arrays, function(a) a$file, ""))
    expect_length(unlisted, 0L)
  }
})

test_that("the manifest's source md5 equals the input file", {
  for (id in golden_cases()) {
    m <- jsonlite::read_json(file.path(golden_root(), id, "manifest.json"))
    src <- golden_source(m)
    skip_if(src == "" || !file.exists(src), paste("input not found for", id))
    expect_identical(unname(tools::md5sum(src)), m$source$md5, info = id)
  }
})

test_that("superassp's loader decodes each input like MATLAB's audioread", {
  for (id in golden_cases()) {
    m <- jsonlite::read_json(file.path(golden_root(), id, "manifest.json"))
    src <- golden_source(m)
    skip_if(src == "" || !file.exists(src), paste("input not found for", id))
    w <- suppressWarnings(.cvp_load_wave(src, m$source$begin, m$source$end, fn = "golden"))
    chk <- read_golden(id, "input_check")
    expect_equal(w$fs, m$source$fs, info = id)
    expect_equal(c(length(w$x), sum(w$x), sum(w$x^2), w$x[1], w$x[length(w$x)]), chk,
                 tolerance = 1e-12, info = id)
  }
})

test_that("the window MATLAB read equals an independent base-R slice (begin, end]", {
  for (id in golden_cases()) {
    m <- jsonlite::read_json(file.path(golden_root(), id, "manifest.json"))
    src <- golden_source(m)
    skip_if(src == "" || !file.exists(src), paste("input not found for", id))
    pcm <- ref_decode_pcm_wav(src)$x[, 1] / 2^(m$source$bits - 1)
    fs <- m$source$fs
    i0 <- if (m$source$begin > 0) round(m$source$begin * fs) + 1 else 1
    i1 <- if (m$source$end > 0) round(m$source$end * fs) else length(pcm)
    expect_equal(c(m$source$first, m$source$last), c(i0, i1), tolerance = 0, info = id)
    ref <- pcm[i0:i1]
    chk <- read_golden(id, "input_check")
    expect_equal(c(length(ref), sum(ref), sum(ref^2), ref[1], ref[length(ref)]), chk,
                 tolerance = 1e-12, info = id)
  }
})

test_that("read_golden restores shapes and complex values", {
  v <- read_golden("vowel_16k", "srh_F0s")
  expect_true(is.numeric(v) && is.null(dim(v)))
  g <- read_golden("vowel_16k", "hmpd_AE")
  expect_true(is.matrix(g))
  E <- read_golden("vowel_16k", "env_te_E")
  expect_true(is.complex(E))
  expect_identical(dim(E), c(3L, 257L))
  expect_error(read_golden("vowel_16k", "nonexistent"), "nonexistent")
  expect_error(read_golden("no_such_case", "srh_F0s"), "no_such_case")
})

test_that("failed or skipped MATLAB steps are documented in PROVENANCE.md", {
  prov <- readLines(file.path(golden_root(), "PROVENANCE.md"))
  for (id in golden_cases()) {
    m <- jsonlite::read_json(file.path(golden_root(), id, "manifest.json"))
    for (k in names(m$status)) if (!identical(m$status[[k]], "ok")) {
      # a row names the case, or says "all except <case>" (cases that did not run the step)
      expect_true(any(grepl(k, prov, fixed = TRUE) &
                        (grepl(id, prov, fixed = TRUE) | grepl("all except", prov, fixed = TRUE))),
                  info = paste("undocumented:", id, k))
    }
  }
})

test_that("HMPD fixtures record MATLAB's random draws", {
  m <- jsonlite::read_json(file.path(golden_root(), "vowel_16k", "manifest.json"))
  expect_identical(m$status$hmpd, "ok")
  u <- read_golden("vowel_16k", "hmpd_u")
  expect_gt(length(u), 0L)
  expect_true(all(u > 0 & u < 1))
})
