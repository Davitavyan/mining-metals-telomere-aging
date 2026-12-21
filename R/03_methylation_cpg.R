## ---------------------------------------------------------------------------
##  03_methylation_cpg.R                                     [ run once ]
##  CpG-level methylation calling (methylKit) and differential methylation
##  between mining-region (MRR) and non-mining-region (NMR) residents,
##  with the genomic annotation used by Figure 2 and Supplementary Table S6.
##
##  Coverage filtering, normalisation and the covariate-adjusted overdispersion
##  model are slow and are not repeated by the figure scripts: the two result
##  files written here are read back by every downstream step, so the published
##  figures and the tables always come from the same call set.
##
##  Inputs   data/methylkits/*.methylKit   (MethylDackel output, see
##                                          shell/bisulfite_preprocessing.sh)
##           results/processed/processed_demo_data.csv (01_preprocess.R)
##  Outputs  results/processed/processed_meth_data.csv   participants x CpGs, % methylation
##           results/tables/methyl_annot_df.csv          methylKit result + annotation
##  Used by  Figure 2A and 2B, Supplementary Table S6, the CpG outcomes of the
##           mixture models
## ---------------------------------------------------------------------------

source("R/00_setup.R")
library(methylKit)
library(ChIPseeker)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)

pm_file   <- file.path(proc_dir, "processed_meth_data.csv")
anno_file <- file.path(tab_dir,  "methyl_annot_df.csv")
if (any(file.exists(c(pm_file, anno_file))) &&
    !identical(Sys.getenv("METH_OVERWRITE"), "yes")) {
  stop("methylation call files exist and are frozen.\n",
       "  To recompute them: METH_OVERWRITE=yes Rscript R/03_methylation_cpg.R")
}

demo  <- read.csv(file.path(proc_dir, "processed_demo_data.csv"), row.names = 1)
files <- list.files(file.path(raw_dir, "methylkits"), full.names = TRUE)
sid   <- gsub("-", "_", sub("_S1_L00[12]", "", basename(files)))
sid   <- paste0(sapply(strsplit(sid, "_"), `[`, 1), "_", sapply(strsplit(sid, "_"), `[`, 2))

## participants with complete covariate information
usable <- sid %in% rownames(demo)[complete.cases(demo[, covars])]
files  <- files[usable]
sid    <- sid[usable]

obj <- methRead(as.list(files), as.list(sid), assembly = "hg38", pipeline = "amp",
                header = TRUE, sep = "\t", context = "CpG", resolution = "base",
                treatment = ifelse(demo[sid, "Status"] == "exposed", 1, 0),
                dbtype = NA, mincov = 100)

## off-target positions: chr4, and chr11 beyond 78,232,764
for (i in seq_along(obj)) {
  if (any(obj[[i]]$chr != "chr4")) obj[[i]] <- obj[[i]][obj[[i]]$chr != "chr4", ]
  dr <- obj[[i]][obj[[i]]$chr == "chr11", ]$start > 78232764
  if (sum(dr) > 0) {
    dropping <- rownames(obj[[i]][obj[[i]]$chr == "chr11", ][dr, ])
    obj[[i]] <- obj[[i]][!(rownames(obj[[i]]) %in% dropping), ]
  }
}

## top 0.1 % of the coverage distribution removed, coverage median-normalised,
## destranded, CpGs covered in at least 20 participants per group
obj  <- filterByCoverage(obj, lo.count = 100, hi.perc = 99.9)
obj  <- normalizeCoverage(obj, method = "median")
meth <- methylKit::unite(obj, destrand = TRUE, min.per.group = 20L)

pm <- percMethylation(meth)
rownames(pm) <- paste0(meth$chr, "_", meth$start)
write.csv(t(pm), pm_file)

## logistic regression of methylated / unmethylated reads on region of residence,
## McCullagh-Nelder overdispersion correction, chi-square test,
## adjusted for age, sex, BMI and smoking
my_diff <- calculateDiffMeth(meth, covariates = demo[meth@sample.ids, covars],
                             overdispersion = "MN", test = "Chisq")

## nearest transcript, UCSC hg38 known-gene model
anno <- annotatePeak(as(my_diff, "GRanges"), level = "transcript", tssRegion = c(-10^6, 0),
                     TxDb = TxDb.Hsapiens.UCSC.hg38.knownGene, annoDb = "org.Hs.eg.db")
anno_df <- as.data.frame(anno)
## CpG identifier, in the form used throughout the pipeline (chr12_949953)
anno_df$site <- paste0(anno_df$seqnames, "_", anno_df$start)
stopifnot(setequal(anno_df$site, rownames(pm)))
write.csv(anno_df, anno_file, row.names = FALSE)

cat("CpGs tested:", nrow(my_diff), "| participants:", length(sid), "\n")
