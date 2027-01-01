# Sister packages (voxitr/rsacc/worldr) are optional, like covarepr.

test_that("every worldr-backed export aborts with the install hint without worldr", {
  testthat::local_mocked_bindings(worldr_available = function() FALSE, .package = "superassp")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "sample wav not found")
  fns <- c("trk_pitch_harvest", "trk_pitch_dio", "trk_cheap_trick", "trk_d4c",
           "trk_intensity_world", "lst_world_synthesis")
  exported <- getNamespaceExports("superassp")
  for (f in fns) {
    expect_true(f %in% exported, info = f)
    expect_match(f, export_policy_regex(), info = f)
    expect_error(getExportedValue("superassp", f)(wav, verbose = FALSE),
                 "needs the worldr package", info = f)
  }
})

test_that("trk_pitch_sacc aborts with the install hint without rsacc", {
  testthat::local_mocked_bindings(rsacc_available = function() FALSE, .package = "superassp")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "sample wav not found")
  expect_error(trk_pitch_sacc(wav, verbose = FALSE), "needs the rsacc package")
})

test_that("lst_voxit aborts with the install hint without voxitr", {
  testthat::local_mocked_bindings(voxitr_available = function() FALSE, .package = "superassp")
  wav <- system.file("samples", "sustained", "a1.wav", package = "superassp")
  skip_if(wav == "", "sample wav not found")
  expect_error(lst_voxit(wav, verbose = FALSE), "needs the voxitr package")
  expect_error(trk_voxit_contours(wav, verbose = FALSE), "needs the voxitr package")
})

test_that("the guards cover every wrapper that calls .require_*()", {
  skip_if_not(dir.exists(test_path("..", "..", "R")), "R sources not available (installed package)")
  src <- list.files(test_path("..", "..", "R"), pattern = "\\.R$", full.names = TRUE)
  skip_if(length(src) == 0, "no R sources (installed or covr layout)")
  hits <- function(fun) {
    out <- unlist(lapply(src, function(p) {
      l <- readLines(p, warn = FALSE)
      regmatches(l, regexpr(sprintf('(?<=\\.%s\\(")[^"]+', fun), l, perl = TRUE))
    }))
    setdiff(out, "fn")
  }
  expect_setequal(hits("require_worldr"),
                  c("trk_pitch_harvest", "trk_pitch_dio", "trk_cheap_trick",
                    "trk_d4c", "trk_intensity_world", "lst_world_synthesis"))
  expect_setequal(hits("require_rsacc"), "trk_pitch_sacc")
  expect_setequal(hits("require_voxitr"), c("lst_voxit", "trk_voxit_contours"))
})
