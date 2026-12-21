## ---------------------------------------------------------------------------
##  00_setup.R
##  Constants, paths and plotting defaults shared by every script.
##  Sourced at the top of all other scripts; run from the repository root.
## ---------------------------------------------------------------------------

library(ggplot2)

## --- paths -----------------------------------------------------------------
## data/      input files (not distributed with this repository, see
##            DATA_AVAILABILITY.md and docs/input_data_schema.md)
## results/   everything the scripts write (not distributed)
raw_dir  <- "data"
proc_dir <- "results/processed"
tab_dir  <- "results/tables"
fig_dir  <- "results/figures"
srv_dir  <- "server"                            # input file for the cluster job
mix_dir  <- "results/mixtures/combined"         # cluster results, MRR + NMR combined
grp_dir  <- c(exposed   = "results/mixtures/exposed_paper",    # cluster results, MRR
              unexposed = "results/mixtures/unexposed_paper")  # cluster results, NMR

for (p in c(proc_dir, tab_dir, fig_dir, srv_dir)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

## --- model specification ---------------------------------------------------
covars <- c("Age", "Smoking", "Gender", "BMI")

## the 19 elements measured by ICP-MS; every element enters every mixture model
metals <- c("Al", "As", "Be", "Ca", "Co", "Cu", "Fe", "I", "Li", "Mg",
            "Mn", "Mo", "Ni", "Sb", "Se", "Ti", "Tl", "V", "Zn")

## differentially methylated CpGs: FDR < 0.05 and |methylation difference| >= 5 pp
dmc      <- c("chr11_9384833", "chr12_949953", "chr3_169764968")
dmc_gene <- c(chr11_9384833 = "IPO7", chr12_949953 = "RAD52", chr3_169764968 = "TERC")

## differentially methylated region: FDR < 0.05 and |methylation difference| >= 1 pp
dmr <- "RAD52"

## methylation targets: the three CpGs and the RAD52 region (reads pooled over the
## region's CpGs; the RAD52_region outcome of the mixture models)
meth_targets <- c(dmc, "RAD52_region")
target_lab   <- c(chr11_9384833 = "chr11:9384833 (IPO7)", chr12_949953 = "chr12:949953 (RAD52)",
                  chr3_169764968 = "chr3:169764968 (TERC)", RAD52_region = "RAD52 region")

## telomere-maintenance pathway nodes with p < 0.05 (Supplementary Figure S4)
psf_report <- c("ATRX", "ERCC4", "HNRNPA1", "HSP90AB1", "NAF1", "RAD52",
                "RAN", "RPA3", "SMC5", "TENT4B", "ZCCHC7")

## the eight outcomes of the mixture models, in figure order
outcomes <- c(tel.corrected = "Telomere Length", chr11_9384833 = "chr11:9384833",
              chr12_949953 = "chr12:949953", chr3_169764968 = "chr3:169764968",
              RAD52_region = "RAD52 region", RAD52 = "RAD52",
              comet_OliveMoment = "comet_OliveMoment", RNAAge = "RNAAge")

## the three biomarkers of Figure 1
bio_lab <- c(tel.corrected = "Telomere Length", comet_OliveMoment = "comet_OliveMoment",
             predicted_RNAAge = "RNA Age")

## --- labels and palettes ---------------------------------------------------
## region of residence: exposed = mining-region residents (MRR),
##                      unexposed = non-mining-region residents (NMR)
group_lab <- c(unexposed = "NMR", exposed = "MRR")
col_fill  <- c(NMR = "#B4C7E7", MRR = "#F8CBAD")
col_line  <- c(NMR = "#4472C4", MRR = "#C00000")
col_hilo  <- c(High = "#E83FD2", Low = "black")

## --- reproducibility --------------------------------------------------------
## one seed for the whole pipeline: bootstraps (WQS), Markov chains (BKMR) and
## the simulation-based steps all start from it
set.seed(2016)
