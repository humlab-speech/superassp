#' SEDREAMS Glottal Closure Instant Detection
#'
#' Detects glottal closure instants (GCIs) using SEDREAMS algorithm.
#' Returns event times (GCI instants), not a regular frame grid.
#'
#' @param listOfFiles Vector of file paths (WAV, MP3, MP4, etc.) to analyze
#' @param beginTime Start time in seconds (0 for beginning of file)
#' @param endTime End time in seconds (0 for end of file)
#' @param f0mean Estimated mean F0 in Hz (scalar or one per file). If NULL, the median F0 of the voiced SRH frames.
#' @param polarity Signal polarity (1 or -1; scalar or one per file). If NULL, detected with RESKEW.
#' @param voiced_only Drop GCIs that fall in unvoiced frames (default TRUE, as in the COVAREP script).
#' @param verbose Show progress messages (default: TRUE)
#'
#' @return
#' Data frame with columns:
#' - `file`: Input file path, as given in `listOfFiles`
#' - `n_gcis`: Number of detected GCIs
#' - `gci_times`: List column of numeric vectors: GCI times in seconds, `gci / fs` with `gci` the 1-based sample index (COVAREP convention: the first sample is at 1/fs), relative to the start of the analysed window. The previous implementation used (gci - 1) / fs.
#'
#' @details
#' Runs the COVAREP-script pipeline on the covarepr port of SEDREAMS
#' \insertCite{Ney2002}{superassp} (`gci_sedreams`): polarity (RESKEW, unless `polarity` is given) is applied to
#' the signal; F0 is tracked with SRH (50-500 Hz, 10 ms); `f0mean` defaults to the
#' median F0 of voiced frames; GCIs are rounded to samples, those below sample 1
#' or non-finite are dropped, and (`voiced_only = TRUE`) so are those falling in
#' unvoiced frames (VUV interpolated to the sample grid, < 0.5); the rest are
#' made unique and sorted.
#'
#' Corrected: signal polarity; GCIs at or before the window start; GCIs in
#' unvoiced regions; duplicated or time-reordered GCIs (a warning is given when
#' covarepr returns them out of order). Not corrected: octave errors of the F0
#' estimate (supply `f0mean` to override), and rounding noise on near-flat input.
#'
#' Audio is read at full bit depth, channel 1. `gci_times` are in seconds
#' relative to the start of the analysed window (`beginTime`). Silent or
#' unvoiced input gives `n_gcis = 0` and a warning; a file that fails to load
#' does not stop the batch (warning, `n_gcis = 0`).
#'
#' **Downstream workflow**:
#' 1. `lst_covarep_gci_sedreams()` detect GCIs
#' 2. `trk_covarep_vq_gci()` voice quality per GCI
#' 3. `lst_covarep_vq()` summarize to scalars
#'
#' @examples
#' \dontrun{
#' # Single file
#' gcis <- lst_covarep_gci_sedreams("speech.wav")
#'
#' # Batch process
#' files <- c("file1.wav", "file2.wav")
#' results <- lst_covarep_gci_sedreams(files)
#'
#' # View results
#' results$gci_times[[1]]  # GCI times for first file (in seconds)
#'
#' # Chain with voice quality analysis
#' vq <- trk_covarep_vq_gci("speech.wav", gci_times = gcis$gci_times[[1]])
#' }
#'
#' @references
#' \insertAllCited{}
#'
#' @usage lst_covarep_gci_sedreams(
#'   listOfFiles,
#'   beginTime = 0,
#'   endTime = 0,
#'   f0mean = NULL,
#'   polarity = NULL,
#'   voiced_only = TRUE,
#'   return_jstf = FALSE,
#'   verbose = TRUE
#' )
#' @param return_jstf Logical. Return JsonTrackObj instead of data.frame? Default FALSE. When both toFile and return_jstf are TRUE, the file is written AND the object returned.
#' @export
lst_covarep_gci_sedreams <- function(listOfFiles,
                                     beginTime = 0.0,
                                     endTime = 0.0,
                                     f0mean = NULL,
                                     polarity = NULL,
                                     voiced_only = TRUE,
                                     return_jstf = FALSE,
                                     verbose = TRUE) {
  .require_covarepr("lst_covarep_gci_sedreams")
  nFiles <- length(listOfFiles)

  beginTime <- if (is.null(beginTime)) 0.0 else beginTime
  endTime <- if (is.null(endTime)) 0.0 else endTime
  beginTime <- fast_recycle_times(beginTime, nFiles)
  endTime <- fast_recycle_times(endTime, nFiles)
  per_file <- function(v) if (is.null(v)) vector("list", nFiles) else as.list(rep_len(v, nFiles))
  if (!is.null(f0mean) && !(is.numeric(f0mean) && all(is.finite(f0mean)) && all(f0mean > 0))) {
    cli::cli_abort("{.arg f0mean} must be NULL or positive finite numbers.")
  }
  if (!is.null(polarity) && !all(polarity %in% c(-1, 1))) {
    cli::cli_abort("{.arg polarity} must be NULL, 1 or -1.")
  }
  if (!(is.logical(voiced_only) && length(voiced_only) == 1L && !is.na(voiced_only))) {
    cli::cli_abort("{.arg voiced_only} must be TRUE or FALSE.")
  }
  f0mean <- per_file(f0mean)
  polarity <- per_file(polarity)

  file_vec <- as.character(listOfFiles)
  n_gcis_vec <- integer(nFiles)
  gci_list <- vector("list", nFiles)

  for (idx in seq_len(nFiles)) {
    f <- listOfFiles[[idx]]
    if (verbose) {
      cli::cli_progress_step("Processing {.file {basename(f)}} ({idx}/{nFiles})")
    }
    # One bad file (unreadable, empty window, silent) must not stop the batch.
    gci_sec <- tryCatch({
      w <- .cvp_load_wave(f, beginTime[idx], endTime[idx], fn = "lst_covarep_gci_sedreams")
      p <- .cvp_gci_pipeline(w$x, w$fs, f0mean = f0mean[[idx]], polarity = polarity[[idx]],
                             voiced_only = voiced_only, fn = "lst_covarep_gci_sedreams", file = f)
      p$gci / w$fs
    }, error = function(e) {
      cli::cli_warn(c("{.fn lst_covarep_gci_sedreams}: {.file {basename(f)}} skipped.",
                      "x" = "{conditionMessage(e)}"))
      numeric(0)
    })
    n_gcis_vec[idx] <- length(gci_sec)
    gci_list[[idx]] <- gci_sec
  }

  if (verbose) {
    cli::cli_progress_done()
  }

  if (return_jstf) {
    results_as_lists <- lapply(seq_len(nFiles), function(i) {
      list(n_gcis = n_gcis_vec[i], gci_times = gci_list[[i]])
    })
    jstf_objs <- build_lst_jstf_objects(
      results = results_as_lists, file_paths = listOfFiles,
      beginTime = beginTime, endTime = endTime,
      function_name = "lst_covarep_gci_sedreams",
      parameters = list(f0mean = unlist(f0mean), polarity = unlist(polarity), voiced_only = voiced_only)
    )
    if (length(jstf_objs) == 1L) return(jstf_objs[[1L]])
    return(jstf_objs)
  }

  data.frame(
    file = file_vec,
    n_gcis = n_gcis_vec,
    gci_times = I(gci_list)  # I() keeps list column
  )
}
