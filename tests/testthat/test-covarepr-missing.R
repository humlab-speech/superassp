# Every covarepr-backed export aborts with the install hint when covarepr is
# absent, and is a permitted export. Replaces the per-wrapper mocks.

test_that("every covarepr-backed export aborts with the install hint without covarepr", {
  testthat::local_mocked_bindings(covarepr_available = function() FALSE)
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "sample wav not found")
  fns <- c("lst_polarity", "trk_pitch_srh", "lst_covarep_gci_sedreams", "trk_covarep_iaif",
           "lst_covarep_vq", "trk_covarep_vq_gci", "trk_peakslope", "trk_covarep_creak",
           "trk_covarep_vad_drugman", "trk_covarep_env_te", "trk_formant_cgdzp", "trk_hmpd",
           "trk_covarep_mdq", "trk_covarep_gci_se_vq")
  exported <- getNamespaceExports("superassp")
  for (f in fns) {
    expect_true(f %in% exported, info = f)
    expect_match(f, export_policy_regex(), info = f)
    expect_error(getExportedValue("superassp", f)(wav, verbose = FALSE),
                 "needs the covarepr package", info = f)
  }
})

test_that("the loop covers every wrapper that calls .require_covarepr()", {
  skip_if_not(dir.exists(test_path("..", "..", "R")), "R sources not available (installed package)")
  src <- list.files(test_path("..", "..", "R"), pattern = "\\.R$", full.names = TRUE)
  hits <- unlist(lapply(src, function(p) {
    l <- readLines(p, warn = FALSE)
    regmatches(l, regexpr('(?<=\\.require_covarepr\\(")[^"]+', l, perl = TRUE))
  }))
  hits <- setdiff(hits, "fn")
  # under covr the R/ dir exists but holds no scannable wrappers
  skip_if(length(hits) == 0L, "no .require_covarepr() call sites found in R/ sources")
  expect_setequal(hits, c("lst_polarity", "trk_pitch_srh", "lst_covarep_gci_sedreams",
                          "trk_covarep_iaif", "lst_covarep_vq", "trk_covarep_vq_gci",
                          "trk_peakslope", "trk_covarep_creak", "trk_covarep_vad_drugman",
                          "trk_covarep_env_te", "trk_formant_cgdzp", "trk_hmpd",
                          "trk_covarep_mdq", "trk_covarep_gci_se_vq"))
})
