# Test-only gate (not package code, not exported). TRUE where covarepr reproduces MATLAB COVAREP bit for bit,
# so the tight parity bounds apply and no known-miss exception is needed. Requires ALL of:
#   * macOS on arm64 (covarepr's measured platform: FFTW twiddles equal Apple __sincos_stret),
#   * the installed covarepr reports an FFTW backend (covarepr:::cvp_numerics_info()$fft starts with "fftw");
#     covarepr 0.2.1 / pocketfft builds, or an absent cvp_numerics_info(), are never exact,
#   * the unset-env default (same as covarepr's helper-0-platform.R, d7f3888): interactive() or NOT_CRAN=true.
# CVP_EXACT=0 forces FALSE. CVP_EXACT=1 only forces TRUE when the platform AND backend conditions already hold;
# it never bypasses them. Any other value of CVP_EXACT is treated as 0 (as in covarepr).
.cvp_exact_platform <- function() {
  if (!(Sys.info()[["sysname"]] == "Darwin" && Sys.info()[["machine"]] %in% c("arm64", "aarch64"))) return(FALSE)
  info <- tryCatch(utils::getFromNamespace("cvp_numerics_info", "covarepr")(), error = function(e) NULL)
  fft <- if (is.null(info)) NA_character_ else as.character(info$fft)[1]
  if (is.na(fft) || !startsWith(fft, "fftw")) return(FALSE)
  e <- Sys.getenv("CVP_EXACT", unset = NA)
  if (!is.na(e)) return(identical(e, "1"))
  interactive() || isTRUE(as.logical(Sys.getenv("NOT_CRAN", "false")))
}
