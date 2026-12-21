## ---------------------------------------------------------------------------
##  run_all.R
##  Runs the pipeline in order, from the repository root:
##
##      Rscript R/run_all.R
##
##  Two steps are left out on purpose and are run once, by hand:
##    R/02_rna_age.R         writes data/Bage.csv; RNAAgeCalc is not
##                           deterministic, so the published ages are frozen
##    R/03_methylation_cpg.R writes the CpG call set; it needs the methylKit
##                           files and takes far longer than the rest
##  Both refuse to overwrite an existing result unless the environment variable
##  named in their header is set.
##
##  Steps 07, 12 and 22 need the cluster output of the mixture models in
##  results/mixtures/ (see server/README.md). They stop with a clear message
##  when it is not there; everything before them runs without it.
## ---------------------------------------------------------------------------

scripts <- c(
  "R/01_preprocess.R",          # analysis tables
  "R/04_methylation_regions.R", # Table S7, region methylation
  "R/05_psf_models.R",          # Table S8, PSF node models
  "R/06_mixture_input.R",       # input file for the cluster job
  "R/07_mixture_results.R",     # Tables S10-S12, cluster output
  "R/10_figure1_tableS3.R",     # Figure 1,  Table S3
  "R/11_figure2_tableS6.R",     # Figure 2,  Table S6
  "R/12_figure3.R",             # Figure 3
  "R/20_figureS1.R",            # Figure S1
  "R/21_figureS4.R",            # Figure S4
  "R/22_figureS6_S7.R",         # Figures S6 and S7
  "R/30_tableS1.R",             # Table S1
  "R/31_tableS4_S9.R",          # Tables S4 and S9
  "R/32_tableS5.R",             # Table S5
  "R/40_methods_correlations.R" # correlations described in the Methods
)

## A step that cannot run - the cluster output is not there yet, an input file
## is missing - is reported and the rest carries on, so that one gap does not
## hide everything behind it.
failed <- character(0)
for (s in scripts) {
  cat("\n=== ", s, " ", strrep("=", max(0, 60 - nchar(s))), "\n", sep = "")
  err <- tryCatch({ source(s, echo = FALSE); NULL }, error = function(e) conditionMessage(e))
  if (!is.null(err)) {
    failed <- c(failed, s)
    cat("!!! ", s, " stopped: ", err, "\n", sep = "")
  }
}

writeLines(capture.output(sessionInfo()), file.path("results", "sessionInfo.txt"))
cat("\nFigures in results/figures, tables in results/tables.\n")
if (length(failed)) {
  cat("Did not finish:\n  ", paste(failed, collapse = "\n  "), "\n", sep = "")
} else {
  cat("All steps finished.\n")
}
