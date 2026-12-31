# HMPD parity bounds copied verbatim from covarepr (tests/testthat/helper-bounds-hmpd.R and
# helper-bounds-features.R), where the owner approved them on 2026-12-14. Do not raise or add one
# without asking.
# hmpd_analysis (same random draws as MATLAB): PDM modulo 2*pi in rad; PDD in interior rows only, absolute
# (covarepr: the first and last 5 rows are not compared; COVAREP_feature_extraction compares HMPDD without the
# first and last 9 voiced rows, QUIRKS M5.3); cepstrally coded AE (amp_enc_method = 2), absolute.
parity_bound_hmpd_pdm <- 6e-9
parity_bound_hmpd_pdd_an <- 8e-9
parity_bound_hmpd_aecep <- 2e-10
parity_feat_hmpdd_edge_rows <- 9
