# run_paper.R: reproduce the main-text figures and the numbers recomputed for
# the manuscript from the derived data in this repository.
#   Rscript run_paper.R
# Needs: fig_cache/, transmission/, robustness_outputs/ (included), the
# processed basemap and rasters in FTS_PROCESSED, and data/derived/*.tif
# (see data/README.md). Outputs go to outputs/.
scripts <- c("R/paper/make_figures.R",          # Figs 1-5
             "R/paper/foregone_generation.R",   # Methods eq. 15, SI Note 8, Table S10
             "R/paper/deterioration_shares.R",  # Methods eq. 12, SI Note 9, Table S11
             "R/paper/si_distribution_tests.R", # SI Note 14, Table S13
             "R/paper/si_robustness_figs.R",    # SI Figs S16-S17
             "R/paper/rank_regressions.R",      # Methods eqs 8, 13, 14; Results 3.3; SI Note 12
             "R/paper/leave_one_out.R",         # SI Note 7, Table S9
             "R/paper/si_figures.R",            # SI Figs S1-S4, S6-S9, S13-S14
             "R/paper/threshold_sensitivity.R") # SI Note 16, Tables S8, S15, S16
for (s in scripts) {
  cat("\n==>", s, "\n")
  status <- system2("Rscript", s)
  if (status != 0) stop("failed: ", s)
}
cat("\nDone. See outputs/.\n")
