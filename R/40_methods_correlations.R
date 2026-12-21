## ---------------------------------------------------------------------------
##  40_methods_correlations.R
##  The rank correlations described in the Methods, with their sensitivity.
##
##    1. each methylation target (the three CpGs and the RAD52 region) and the
##       RAD52 PSF node score against telomere length and the Olive tail
##       moment, overall and within each region of residence
##    2. the three RAD52 measures against each other (CpG, region and PSF node
##       score), overall and within each region: nine tests
##
##  Spearman's rho throughout, on the uncapped methylation values, with
##  Benjamini-Hochberg correction within each set and the smallest |rho| the
##  design could detect with 80 % power at alpha = 0.05 (Fisher z with the
##  variance inflation 1.06/(n-3) appropriate to rank correlations).
##
##  These results are not displayed in a figure or a numbered supplementary
##  table of the current manuscript; the script is kept because the Methods
##  describe the analysis.
##
##  Inputs   results/processed/processed_demo_data.csv, processed_psf_data.csv,
##           processed_meth_data.csv, processed_region_meth_data.csv
##  Outputs  results/tables/methylation_biomarker_correlations.csv
##           results/tables/rad52_measures_correlations.csv
## ---------------------------------------------------------------------------

source("R/00_setup.R")

demo_data <- read.csv(file.path(proc_dir, "processed_demo_data.csv"),        row.names = 1)
psf_data  <- read.csv(file.path(proc_dir, "processed_psf_data.csv"),         row.names = 1)
meth_data <- read.csv(file.path(proc_dir, "processed_meth_data.csv"),        row.names = 1)
reg_meth  <- read.csv(file.path(proc_dir, "processed_region_meth_data.csv"), row.names = 1)

cor_lab <- c(tel.corrected = "Telomere Length", comet_OliveMoment = "comet_OliveMoment")

cd <- merge(meth_data[, dmc], demo_data[, c("Status", names(cor_lab))],
            by = "row.names", all.y = TRUE)
rownames(cd) <- cd$Row.names; cd$Row.names <- NULL
cd$RAD52_region <- reg_meth[rownames(cd), dmr]
cd$RAD52        <- psf_data[rownames(cd), "RAD52"]
cd <- cd[!is.na(cd$Status), ]
cd$Group <- factor(group_lab[as.character(cd$Status)], levels = c("NMR", "MRR"))

## --- methylation targets and the RAD52 node against the two biomarkers ------
cor_tab <- do.call(rbind, lapply(c(meth_targets, "RAD52"), function(y)
  do.call(rbind, lapply(names(cor_lab), function(x) {
    f <- function(z) {
      ct <- suppressWarnings(cor.test(z[[x]], z[[y]], method = "spearman", exact = FALSE))
      c(r = unname(ct$estimate), p = ct$p.value, n = sum(complete.cases(z[, c(x, y)])))
    }
    rbind(data.frame(target = y, biomarker = x, stratum = "Overall", t(f(cd))),
          data.frame(target = y, biomarker = x, stratum = "NMR", t(f(cd[cd$Group == "NMR", ]))),
          data.frame(target = y, biomarker = x, stratum = "MRR", t(f(cd[cd$Group == "MRR", ]))))
  }))))
cor_tab$`Detectable |r| (80% power)` <-
  tanh((qnorm(0.975) + qnorm(0.80)) * sqrt(1.06 / (cor_tab$n - 3)))
cor_tab$fdr <- p.adjust(cor_tab$p, method = "BH")
write.csv(cor_tab, file.path(tab_dir, "methylation_biomarker_correlations.csv"), row.names = FALSE)

## --- the three RAD52 measures against each other ----------------------------
rad52_pairs <- rbind(c("chr12_949953", "RAD52"), c("RAD52_region", "RAD52"),
                     c("chr12_949953", "RAD52_region"))
rad52_cor <- do.call(rbind, lapply(seq_len(nrow(rad52_pairs)), function(i) {
  x <- rad52_pairs[i, 1]; y <- rad52_pairs[i, 2]
  do.call(rbind, lapply(c("Overall", "NMR", "MRR"), function(s) {
    z  <- if (s == "Overall") cd else cd[cd$Group == s, ]
    ct <- suppressWarnings(cor.test(z[[x]], z[[y]], method = "spearman", exact = FALSE))
    data.frame(x = x, y = y, stratum = s, r = unname(ct$estimate), p = ct$p.value,
               n = sum(complete.cases(z[, c(x, y)])))
  }))
}))
rad52_cor$fdr <- p.adjust(rad52_cor$p, method = "BH")
write.csv(rad52_cor, file.path(tab_dir, "rad52_measures_correlations.csv"), row.names = FALSE)

print(rad52_cor, digits = 3, row.names = FALSE)
