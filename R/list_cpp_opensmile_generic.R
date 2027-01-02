# Errors from decoding or from openSMILE, re-raised with the file they concern.
.smile_call <- function(expr, file) {
  tryCatch(expr, error = function(e) {
    cli::cli_abort("openSMILE feature extraction failed for {.file {basename(file)}}.",
                   parent = e)
  })
}

#' Generic OpenSMILE Feature Extraction using C++
#'
#' Internal function that extracts OpenSMILE features using the C++ implementation
#'
#' @param file Path to audio file
#' @param config_name Name of the config file (without extension)
#' @param config_dir Directory path relative to inst/opensmile/config
#' @param feature_set_name Name for verbose output
#' @param beginTime Start time in seconds
#' @param endTime End time in seconds  
#' @param verbose Print processing information
#' @return Named list with acoustic features
#' @keywords internal
opensmile_extract_generic <- function(file, config_name, config_dir, 
                                     feature_set_name = "features",
                                     beginTime = 0, endTime = 0,
                                     verbose = FALSE) {
  
  # Convert time parameters
  bt <- if (beginTime == 0) 0 else beginTime
  et <- if (endTime == 0) NULL else endTime
  
  # Get config file path
  config_file <- system.file("opensmile", "config", config_dir, config_name,
                            package = "superassp")
  
  if (config_file == "" || !file.exists(config_file)) {
    cli::cli_abort("OpenSMILE config file not found: {.file {file.path(config_dir, config_name)}}")
  }

  # CI diagnostic: pairs with the OPENSMILE_TRACE macro in
  # src/opensmile_wrapper.cpp (see SUPERASSP_OPENSMILE_TRACE in
  # R-CMD-check.yaml). Confirms whether a windows crash happens before or
  # after entering the native call. Remove alongside that macro once fixed.
  .opensmile_trace <- Sys.getenv("SUPERASSP_OPENSMILE_TRACE", "") != ""
  if (.opensmile_trace) {
    cat("[opensmile_trace] R: config_file=", config_file, "\n", sep = "")
    flush(stdout())
  }

  # Load audio with av package (universal format support)
  # Resample to 16kHz as expected by OpenSMILE configs
  audio_obj <- av_to_asspDataObj(
    file,
    start_time = bt,
    end_time = et,
    target_sample_rate = 16000
  )

  if (.opensmile_trace) {
    cat("[opensmile_trace] R: audio_obj loaded, entering opensmile_extract_cpp()\n")
    flush(stdout())
  }

  # Call C++ extraction function
  result <- .smile_call(
    opensmile_extract_cpp(audio_obj, config_file, feature_set_name, verbose), file)

  if (.opensmile_trace) {
    cat("[opensmile_trace] R: opensmile_extract_cpp() returned\n")
    flush(stdout())
  }

  return(result)
}


#' Compute eGeMAPS Features (C++ Implementation)
#'
#' Extracts Extended Geneva Minimalistic Acoustic Parameter Set (eGeMAPS) features
#' using OpenSMILE C++ library.
#'
#' @param file Path to audio file
#' @param beginTime Start time in seconds (default: 0)
#' @param endTime End time in seconds (default: 0 = end of file)
#' @param verbose Print processing information (default: FALSE)
#' @return Named list with 88 eGeMAPS features
#' @keywords internal
lst_eGeMAPS_cpp <- function(file, beginTime = 0, endTime = 0, verbose = FALSE) {
  opensmile_extract_generic(
    file,
    config_name = "eGeMAPSv02_external.conf",
    config_dir = "egemaps/v02",
    feature_set_name = "eGeMAPS",
    beginTime = beginTime,
    endTime = endTime,
    verbose = verbose
  )
}

#' Compute ComParE 2016 Features (C++ Implementation)
#'
#' Extracts ComParE 2016 features using OpenSMILE C++ library.
#'
#' @param file Path to audio file
#' @param beginTime Start time in seconds (default: 0)
#' @param endTime End time in seconds (default: 0 = end of file)
#' @param verbose Print processing information (default: FALSE)
#' @return Named list with 6373 ComParE features
#' @keywords internal
lst_ComParE_2016_cpp <- function(file, beginTime = 0, endTime = 0, verbose = FALSE) {
  opensmile_extract_generic(
    file,
    config_name = "ComParE_2016_external.conf",
    config_dir = "compare16",
    feature_set_name = "ComParE 2016",
    beginTime = beginTime,
    endTime = endTime,
    verbose = verbose
  )
}
