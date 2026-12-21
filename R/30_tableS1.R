## ---------------------------------------------------------------------------
##  30_tableS1.R
##  Supplementary Table S1: characteristics of the study participants and the
##  data available for each of them, over all recruited participants.
##
##  Continuous variables: mean (SD), two-sided Wilcoxon rank-sum test.
##  Categorical variables: n (%), Fisher's exact test.
##  Coding of the source table: Gender 1 = male, 2 = female; Smoking 0 = no,
##  1 = yes; Site 1 = the NMR locality, 2-4 = the three MRR localities.
##
##  The same script writes the element concentrations by group, which the
##  Methods describe (median and interquartile range, Wilcoxon rank-sum test
##  with Benjamini-Hochberg correction over the 19 elements, and the share of
##  values at the detection limit).
##
##  Inputs   results/processed/preprocessed.rds          (01_preprocess.R)
##           results/processed/processed_meth_data.csv   (03_methylation_cpg.R)
##  Outputs  results/tables/TableS1_participants.csv
##           results/tables/element_concentrations.csv   (Methods)
##  Paper    Supplementary Table S1
## ---------------------------------------------------------------------------

source("R/00_setup.R")

pre          <- readRDS(file.path(proc_dir, "preprocessed.rds"))
dem_metal    <- pre$dem_metal
metal_raw    <- pre$metal_raw
coldata_full <- pre$coldata_full
demo_full    <- pre$demo_full
psf_full     <- pre$psf_full
seq_id_full  <- pre$seq_id_full

t1 <- dem_metal[dem_metal$Status %in% names(group_lab), ]
t1$Group <- factor(group_lab[t1$Status], levels = c("MRR", "NMR"))
for (v in c("Age", "BMI", "Residence_time", "Gender", "Smoking")) t1[, v] <- as.numeric(t1[, v])

## --- data available per participant -----------------------------------------
meth_ids <- rownames(read.csv(file.path(proc_dir, "processed_meth_data.csv"), row.names = 1))
avail <- data.frame(
  "Metal panel, all 19 elements"  = rownames(t1) %in% rownames(metal_raw)[complete.cases(metal_raw[, metals])],
  "Metal panel, any element"      = rownames(t1) %in% rownames(metal_raw),
  "qPCR telomere length"          = !is.na(coldata_full[rownames(t1), "tel.corrected"]),
  "Q-FISH telomere length"        = !is.na(coldata_full[rownames(t1), "LTL.Average.a.u."]),
  "Comet assay"                   = !is.na(coldata_full[rownames(t1), "comet_OliveMoment"]),
  "RNA-seq, predicted RNA age"    = !is.na(demo_full[rownames(t1), "predicted_RNAAge"]),
  "RNA-seq, PSF scores"           = rownames(t1) %in% rownames(psf_full),
  "Targeted bisulfite sequencing" = seq_id_full[match(rownames(t1), rownames(coldata_full))] %in% meth_ids,
  check.names = FALSE)

cont <- c(Age = "Age, years", BMI = "BMI, kg/m2", Residence_time = "Residence time, years")
tab_cont <- do.call(rbind, lapply(names(cont), function(v) {
  s <- tapply(t1[, v], t1$Group, function(x) sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE),
                                                     sd(x, na.rm = TRUE)))
  data.frame(Characteristic = paste0(cont[[v]], ", mean (SD)"), MRR = s[["MRR"]], NMR = s[["NMR"]],
             p = wilcox.test(t1[, v] ~ t1$Group, exact = FALSE)$p.value)
}))
cat_v <- list("Women, n (%)" = t1$Gender == 2, "Smokers, n (%)" = t1$Smoking == 1)
tab_cat <- do.call(rbind, lapply(names(cat_v), function(k) {
  s <- tapply(cat_v[[k]], t1$Group, function(x) sprintf("%d (%.0f)", sum(x, na.rm = TRUE),
                                                        100 * mean(x, na.rm = TRUE)))
  data.frame(Characteristic = k, MRR = s[["MRR"]], NMR = s[["NMR"]],
             p = fisher.test(table(cat_v[[k]], t1$Group))$p.value)
}))
site_n <- tapply(t1$Site, t1$Group, function(x) paste(table(x), collapse = " / "))

tab1 <- rbind(
  data.frame(Characteristic = "Participants, n",
             MRR = sum(t1$Group == "MRR"), NMR = sum(t1$Group == "NMR"), p = NA),
  data.frame(Characteristic = "Recruitment localities, n per locality",
             MRR = site_n[["MRR"]], NMR = site_n[["NMR"]], p = NA),
  tab_cont[1, ], tab_cat[1, ], tab_cont[2, ], tab_cat[2, ], tab_cont[3, ],
  data.frame(Characteristic = paste0(colnames(avail), ", n"),
             MRR = colSums(avail[t1$Group == "MRR", ]), NMR = colSums(avail[t1$Group == "NMR", ]),
             p = NA))
rownames(tab1) <- NULL
write.csv(tab1, file.path(tab_dir, "TableS1_participants.csv"), row.names = FALSE)
print(tab1, row.names = FALSE)

## --- element concentrations by group (Methods) ------------------------------
el_id <- intersect(rownames(t1), rownames(metal_raw))
el    <- data.frame(Group = t1[el_id, "Group"], metal_raw[el_id, metals])
tab2 <- do.call(rbind, lapply(metals, function(m) {
  x <- el[[m]]; g <- el$Group
  s <- tapply(x, g, function(z) sprintf("%.3g (%.3g-%.3g)", median(z, na.rm = TRUE),
                                        quantile(z, 0.25, na.rm = TRUE),
                                        quantile(z, 0.75, na.rm = TRUE)))
  q <- tapply(x, g, quantile, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
  data.frame(Element = m, n_MRR = sum(!is.na(x[g == "MRR"])), n_NMR = sum(!is.na(x[g == "NMR"])),
             MRR = s[["MRR"]], NMR = s[["NMR"]],
             MRR_median = q$MRR[[2]], MRR_q1 = q$MRR[[1]], MRR_q3 = q$MRR[[3]],
             NMR_median = q$NMR[[2]], NMR_q1 = q$NMR[[1]], NMR_q3 = q$NMR[[3]],
             ratio_MRR_NMR = median(x[g == "MRR"], na.rm = TRUE) / median(x[g == "NMR"], na.rm = TRUE),
             pct_at_lowest = 100 * mean(x == min(x, na.rm = TRUE), na.rm = TRUE),
             p = wilcox.test(x ~ g, exact = FALSE)$p.value)
}))
tab2$fdr <- p.adjust(tab2$p, method = "BH")
write.csv(tab2, file.path(tab_dir, "element_concentrations.csv"), row.names = FALSE)
