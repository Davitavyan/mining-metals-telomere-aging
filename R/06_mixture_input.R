## ---------------------------------------------------------------------------
##  06_mixture_input.R
##  Builds the single input file of the element-mixture models and reports the
##  analysis set of each outcome.
##
##  One table, one row per participant: region of residence, the covariates,
##  the eight outcomes and the 19 z-scored element concentrations. Each model
##  then uses the participants with that outcome, all 19 elements and the
##  covariates. The file is uploaded to the cluster and fitted there by
##  server/metal_mixtures_combined.R (MRR and NMR together, the main models)
##  and server/metal_mixtures_by_group.R (one group at a time).
##
##  Inputs   results/processed/processed_demo_data.csv,
##           processed_metal_zdata.csv, processed_psf_data.csv  (01_preprocess.R)
##           results/processed/processed_meth_data.csv          (03)
##           results/processed/processed_region_meth_data.csv   (04)
##  Outputs  server/metal_mixture_input.csv
##           results/tables/mixture_analysis_sets.csv
## ---------------------------------------------------------------------------

source("R/00_setup.R")

psf_data  <- read.csv(file.path(proc_dir, "processed_psf_data.csv"),         row.names = 1)
metal_z   <- read.csv(file.path(proc_dir, "processed_metal_zdata.csv"),      row.names = 1)
demo_data <- read.csv(file.path(proc_dir, "processed_demo_data.csv"),        row.names = 1)
meth_data <- read.csv(file.path(proc_dir, "processed_meth_data.csv"),        row.names = 1)
reg_meth  <- read.csv(file.path(proc_dir, "processed_region_meth_data.csv"), row.names = 1)

## predicted RNA age enters the mixture models as a z-score; telomere length,
## the Olive tail moment and the methylation outcomes keep their own units
demo_data$RNAAge <- as.numeric(scale(demo_data$predicted_RNAAge))

mix_id <- rownames(demo_data)
mix <- data.frame(demo_data[, c("Status", covars, "tel.corrected", "comet_OliveMoment", "RNAAge")],
                  metal_z[mix_id, metals],
                  meth_data[mix_id, dmc],
                  RAD52_region = reg_meth[mix_id, dmr],
                  RAD52        = psf_data[mix_id, "RAD52"])
rownames(mix) <- mix_id
stopifnot(all(names(outcomes) %in% colnames(mix)))

mix_n <- data.frame(outcome = unname(outcomes), t(sapply(names(outcomes), function(y) {
  k <- complete.cases(mix[, c(y, metals, covars)])
  c(n = sum(k), NMR = sum(k & mix$Status == "unexposed"), MRR = sum(k & mix$Status == "exposed"))
})))

write.csv(mix,   file.path(srv_dir, "metal_mixture_input.csv"))
write.csv(mix_n, file.path(tab_dir, "mixture_analysis_sets.csv"), row.names = FALSE)
print(mix_n, row.names = FALSE)
