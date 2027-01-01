# The export-policy regex, shared by test-export-policy.R and the
# missing-covarepr loop test (test-covarepr-missing.R).
export_policy_regex <- function() {
  paste0(
    "^(trk_|lst_|ucnv_|read_|write_|geom_",
    "|sample_rate$|n_records$|signal_duration$|start_time$|track_names$",
    "|file_path$|track_formats$",
    "|dur$|numRecs$|rate$|startTime$|tracks$",
    "|ggtrack$|get_track_label$|get_track_label_expr$",
    ")"
  )
}
