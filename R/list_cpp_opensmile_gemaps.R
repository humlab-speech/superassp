#' Compute the GeMAPS openSMILE feature set (C++ Implementation)
#'
#' This function applies the "The Geneva Minimalistic Acoustic Parameter Set
#' (GeMAPS) for Voice Research and Affective Computing" (the *Geneva Minimalistic Standard Parameter Set*, GeMAPS v0.1b)
#' \insertCite{Eyben.2015.10.1109/taffc.2015.2457417}{superassp} to a portion of a recording
#' using the native OpenSMILE C++ library for maximum performance.
#' 
#' @details The GeMAPS feature set consists of 62 static acoustic features
#'   (pitch, jitter, shimmer, formants, HNR, spectral balance, and loudness)
#'   computed via the openSMILE C++ library directly (3-5x faster than the
#'   Python implementation). See the openSMILE GeMAPS paper
#'   (\insertCite{Eyben.2015.10.1109/taffc.2015.2457417}{superassp}) for the
#'   full definition of each descriptor and functional.
#' @param listOfFiles The full path to the sound file.
#' @param beginTime The starting time of the section of the sound files that
#'   should be analysed (in seconds).
#' @param endTime The end time of the section of the sound files that should be
#'   analysed (in seconds). Use 0 for end of file.
#' @param explicitExt The file extension of the slice file where the results
#'   should be stored. Default "gem".
#' @param verbose Logical. Print processing information (default: FALSE).
#' @param toFile Logical. If TRUE, write results to JSTF file. Default FALSE.
#' @param return_jstf Logical. Return JsonTrackObj instead of list? Default FALSE.
#'   When both toFile and return_jstf are TRUE, writes the file AND returns the object.
#' @param outputDirectory Character. Output directory path. Default NULL (use input directory).
#'
#' @return If \code{return_jstf=FALSE} and \code{toFile=FALSE} (default), a named list of 62 acoustic values.
#'   If \code{toFile=TRUE}, invisibly returns the path(s) to the written JSTF file(s).
#'   If \code{return_jstf=TRUE}, returns a JsonTrackObj.
#'   
#' @usage lst_GeMAPS(
#'   listOfFiles,
#'   beginTime = 0,
#'   endTime = 0,
#'   explicitExt = "gem",
#'   verbose = FALSE,
#'   toFile = FALSE,
#'   return_jstf = FALSE,
#'   outputDirectory = NULL
#' )
#' @export
#'
#' @references \insertAllCited{}
#'
#' @examples
#' \dontrun{
#' # Using C++ implementation (default, fastest)
#' gemaps <- lst_GeMAPS("audio.wav")
#' 
#' # With time windowing
#' gemaps <- lst_GeMAPS("audio.wav", beginTime = 1.0, endTime = 3.0)
#'
#' # Write results to JSTF file
#' lst_GeMAPS("audio.wav", toFile = TRUE)  # Creates audio.gem
#'
#' # Read back and convert to data.frame
#' track <- read_track("audio.gem")
#' df <- as.data.frame(track)
#' head(df)  # Shows begin_time, end_time, and all 62 GeMAPS features
#' }
lst_GeMAPS <- function(listOfFiles,
                       beginTime = 0,
                       endTime = 0,
                       explicitExt = "gem",
                       verbose = FALSE,
                       toFile = FALSE,
                       return_jstf = FALSE,
                       outputDirectory = NULL) {

  origSoundFile <- normalizePath(listOfFiles, mustWork = TRUE)
  if (!file.exists(origSoundFile)) {
    cli::cli_abort("Unable to open sound file {.file {listOfFiles}}.")
  }

  result <- lst_GeMAPS_cpp(origSoundFile, beginTime, endTime, verbose)

  if ((toFile || return_jstf) && !is.null(result)) {
    audio_info <- media_info(origSoundFile)
    sr <- audio_info$audio$sample_rate
    audio_duration <- audio_info$duration
    obj <- create_json_track_obj(
      results = result,
      function_name = "lst_GeMAPS",
      file_path = origSoundFile,
      sample_rate = sr,
      audio_duration = audio_duration,
      beginTime = beginTime,
      endTime = if (endTime > 0) endTime else audio_duration,
      parameters = list()
    )
    if (toFile) {
      base_name <- tools::file_path_sans_ext(basename(origSoundFile))
      out_dir <- if (is.null(outputDirectory)) dirname(origSoundFile) else outputDirectory
      output_path <- file.path(out_dir, paste0(base_name, ".", explicitExt))
      write_jstf(obj, output_path)
      if (!return_jstf) return(invisible(output_path))
    }
    if (return_jstf) return(obj)
  }

  return(result)

}

#' GeMAPS C++ Implementation (Internal)
#' @keywords internal
#' @noRd
lst_GeMAPS_cpp <- function(file, beginTime = 0, endTime = 0, verbose = FALSE) {
  
  # Convert time parameters
  bt <- if (beginTime == 0) 0 else beginTime
  et <- if (endTime == 0) NULL else endTime
  
  # Load audio with av package (universal format support)
  # Resample to 16kHz as expected by GeMAPS config
  audio_obj <- av_to_asspDataObj(
    file,
    start_time = bt,
    end_time = et,
    target_sample_rate = 16000
  )
  
  # Get config file path
  config_file <- system.file("opensmile", "config", "gemaps", "v01b",
                             "GeMAPSv01b_external.conf",
                             package = "superassp")
  
  if (config_file == "" || !file.exists(config_file)) {
    cli::cli_abort(c("OpenSMILE GeMAPS config file not found.",
                     "i" = "Package installation may be incomplete."))
  }
  
  # Call C++ wrapper
  result <- .smile_call(opensmile_gemaps_cpp(audio_obj, config_file, verbose), file)
  
  return(result)
}

# Set function attributes
attr(lst_GeMAPS, "tracks") <- c(
  "F0semitoneFrom27.5Hz_sma3nz_amean", "F0semitoneFrom27.5Hz_sma3nz_stddevNorm",
  "F0semitoneFrom27.5Hz_sma3nz_percentile20.0", "F0semitoneFrom27.5Hz_sma3nz_percentile50.0",
  "F0semitoneFrom27.5Hz_sma3nz_percentile80.0", "F0semitoneFrom27.5Hz_sma3nz_pctlrange0-2",
  "F0semitoneFrom27.5Hz_sma3nz_meanRisingSlope", "F0semitoneFrom27.5Hz_sma3nz_stddevRisingSlope",
  "F0semitoneFrom27.5Hz_sma3nz_meanFallingSlope", "F0semitoneFrom27.5Hz_sma3nz_stddevFallingSlope",
  "loudness_sma3_amean", "loudness_sma3_stddevNorm", "loudness_sma3_percentile20.0",
  "loudness_sma3_percentile50.0", "loudness_sma3_percentile80.0",
  "loudness_sma3_pctlrange0-2", "loudness_sma3_meanRisingSlope",
  "loudness_sma3_stddevRisingSlope", "loudness_sma3_meanFallingSlope",
  "loudness_sma3_stddevFallingSlope", "jitterLocal_sma3nz_amean",
  "jitterLocal_sma3nz_stddevNorm", "shimmerLocaldB_sma3nz_amean",
  "shimmerLocaldB_sma3nz_stddevNorm", "HNRdBACF_sma3nz_amean",
  "HNRdBACF_sma3nz_stddevNorm", "logRelF0-H1-H2_sma3nz_amean",
  "logRelF0-H1-H2_sma3nz_stddevNorm", "logRelF0-H1-A3_sma3nz_amean",
  "logRelF0-H1-A3_sma3nz_stddevNorm", "F1frequency_sma3nz_amean",
  "F1frequency_sma3nz_stddevNorm", "F1bandwidth_sma3nz_amean",
  "F1bandwidth_sma3nz_stddevNorm", "F1amplitudeLogRelF0_sma3nz_amean",
  "F1amplitudeLogRelF0_sma3nz_stddevNorm", "F2frequency_sma3nz_amean",
  "F2frequency_sma3nz_stddevNorm", "F2amplitudeLogRelF0_sma3nz_amean",
  "F2amplitudeLogRelF0_sma3nz_stddevNorm", "F3frequency_sma3nz_amean",
  "F3frequency_sma3nz_stddevNorm", "F3amplitudeLogRelF0_sma3nz_amean",
  "F3amplitudeLogRelF0_sma3nz_stddevNorm", "alphaRatioV_sma3nz_amean",
  "alphaRatioV_sma3nz_stddevNorm", "hammarbergIndexV_sma3nz_amean",
  "hammarbergIndexV_sma3nz_stddevNorm", "slopeV0-500_sma3nz_amean",
  "slopeV0-500_sma3nz_stddevNorm", "slopeV500-1500_sma3nz_amean",
  "slopeV500-1500_sma3nz_stddevNorm", "alphaRatioUV_sma3nz_amean",
  "hammarbergIndexUV_sma3nz_amean", "slopeUV0-500_sma3nz_amean",
  "slopeUV500-1500_sma3nz_amean", "loudnessPeaksPerSec", "VoicedSegmentsPerSec",
  "MeanVoicedSegmentLengthSec", "StddevVoicedSegmentLengthSec",
  "MeanUnvoicedSegmentLength", "StddevUnvoicedSegmentLength"
)


# Set function attributes
attr(lst_GeMAPS, "ext") <- "gem"
attr(lst_GeMAPS, "outputType") <- "JSTF"
attr(lst_GeMAPS, "format") <- "JSON"
