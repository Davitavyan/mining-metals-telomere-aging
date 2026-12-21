## ---------------------------------------------------------------------------
##  02_rna_age.R                                            [ run once ]
##  Transcriptomic (RNA) age from the blood RNA-seq count matrix, RNAAgeCalc.
##
##  RNAAgeCalc::predict_age() does not return identical values on repeated runs,
##  so this script is run once and its result is frozen in data/Bage.csv. Every
##  downstream script reads that file; re-running this script changes the
##  published numbers and is therefore guarded below.
##
##  Inputs   results/processed/processed_exp_data.csv (01_preprocess.R)
##           data/sample_ages.csv
##  Output   data/Bage.csv  (participant x predicted_RNAAge)
##  Used by  Figure 1, Figure S1A, Supplementary Tables S3 and S4,
##           the RNAAge outcome of the mixture models
## ---------------------------------------------------------------------------

source("R/00_setup.R")
library(RNAAgeCalc)

out_file <- file.path(raw_dir, "Bage.csv")
if (file.exists(out_file) && !identical(Sys.getenv("RNAAGE_OVERWRITE"), "yes")) {
  stop(out_file, " exists. The published RNA ages are frozen in it.\n",
       "  To recompute them: RNAAGE_OVERWRITE=yes Rscript R/02_rna_age.R")
}

## genes with at least five reads in at least five participants
exp_data <- read.csv(file.path(proc_dir, "processed_exp_data.csv"), row.names = 1)
counts   <- exp_data[rowSums(exp_data >= 5) >= 5, ]

chron_ages <- read.csv(file.path(raw_dir, "sample_ages.csv"))
colnames(chron_ages) <- c("SampleID", "Age")
chron_ages <- chron_ages[chron_ages$SampleID %in% rownames(counts), ]
counts     <- counts[chron_ages$SampleID, ]
rownames(chron_ages) <- seq_len(nrow(chron_ages))

## blood signature, full ("all") gene set, European-ancestry model,
## chronological age supplied for calibration
res <- predict_age(exprdata  = as.data.frame(t(counts)),
                   tissue    = "blood",
                   exprtype  = "counts",
                   idtype    = "SYMBOL",
                   stype     = "caucasian",
                   signature = "all",
                   chronage  = chron_ages)

rownames(res) <- gsub("X", "", rownames(res))
bage <- data.frame(predicted_RNAAge = res[chron_ages$SampleID, "RNAAge"],
                   row.names = chron_ages$SampleID)
write.csv(bage, out_file)
