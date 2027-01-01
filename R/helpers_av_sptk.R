##' Convert SPTK REAPER epoch times to pitch mark AsspDataObj
##'
##' @param epoch_times Vector of epoch times in seconds (irregular intervals)
##' @param sample_rate Original audio sample rate
##' @param windowShift Frame shift in milliseconds
##' @return AsspDataObj with pm (pitch mark) track as binary indicator
##' @keywords internal
create_pitchmark_asspobj <- function(epoch_times, sample_rate, windowShift) {
  frame_rate <- 1000.0 / windowShift
  frame_shift_sec <- windowShift / 1000.0

  # Track values are stored as doubles in memory (AsspDataObj convention);
  # trackFormats = "INT16" is only the on-disk storage hint. Values are 0/1.
  if (length(epoch_times) == 0) {
    n_frames <- 1L
    pm_values <- matrix(0.0, nrow = 1, ncol = 1)
  } else {
    max_time <- max(epoch_times)
    n_frames <- as.integer(ceiling(max_time / frame_shift_sec)) + 1L
    pm_values <- matrix(0.0, nrow = n_frames, ncol = 1)
    for (epoch_time in epoch_times) {
      frame_idx <- as.integer(floor(epoch_time / frame_shift_sec)) + 1L
      if (frame_idx > 0 && frame_idx <= n_frames) {
        pm_values[frame_idx, 1] <- 1.0
      }
    }
  }

  out_obj <- new_asspdataobj(
    tracks = list(pm = pm_values),
    sampleRate = frame_rate,
    trackFormats = "INT16",
    endRecord = n_frames,
    # origFreq must be double: the SSFF writer reads it via REAL() (dataobj.c)
    origFreq = as.double(sample_rate),
    fileInfo = c(20L, 2L)
  )

  # Store raw epoch times as attribute for advanced users
  attr(out_obj, "epoch_times") <- epoch_times
  attr(out_obj, "n_epochs") <- length(epoch_times)
  out_obj
}
