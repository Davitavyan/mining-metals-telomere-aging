## ---------------------------------------------------------------------------
##  04_methylation_regions.R
##  Region-level methylation: the targeted regions tested as units, with the
##  methylated and unmethylated reads of all of a region's CpGs summed within
##  each participant.
##
##  Reads are imported at a minimum coverage of 10 per CpG here (100 at CpG
##  level in 03_methylation_cpg.R) and are not coverage-normalised, so a region
##  can contain more CpGs than the CpG-level table.
##
##  Inputs   data/methylkits/*.methylKit, data/coordinates.csv
##           results/processed/processed_demo_data.csv (01_preprocess.R)
##  Outputs  results/tables/TableS7_region_differential_methylation.csv
##           results/processed/processed_region_meth_data.csv
##                 participants x regions, % methylation (reads pooled over the
##                 region's CpGs); its RAD52 column is the RAD52_region outcome
##                 of the mixture models
##  Paper    Supplementary Table S7
## ---------------------------------------------------------------------------

source("R/00_setup.R")
library(methylKit)

demo_data <- read.csv(file.path(proc_dir, "processed_demo_data.csv"), row.names = 1)

## --- amplicon design -> one genomic range per targeted region ---------------
design <- read.csv(file.path(raw_dir, "coordinates.csv"), check.names = FALSE)
design <- data.frame(gene   = sub("_\\d+$", "", design$Name),
                     region = design[["CpG/region"]],
                     chr    = paste0("chr", design$Chromosome),
                     start  = design[["Genomic coordinates"]],
                     end    = design[[6]])
## genes with more than one targeted region keep the region number (TERT_1, TERT_3)
multi <- tapply(design$region, design$gene, function(x) length(unique(x)) > 1)
design$region_id <- ifelse(multi[design$gene], paste0(design$gene, "_", design$region), design$gene)

amp_gr    <- GRanges(design$chr, IRanges(design$start, design$end), region = design$region_id)
region_gr <- unlist(range(split(amp_gr, amp_gr$region)))
region_gr$region <- names(region_gr)
names(region_gr) <- NULL

## --- read counts, >= 10 reads per CpG, not normalised -----------------------
mk_files <- list.files(file.path(raw_dir, "methylkits"), pattern = "\\.methylKit$", full.names = TRUE)
mk_sid   <- gsub("-", "_", sub("_S1_L00[12]", "", basename(mk_files)))
mk_sid   <- paste0(sapply(strsplit(mk_sid, "_"), `[`, 1), "_", sapply(strsplit(mk_sid, "_"), `[`, 2))
mk_ok    <- mk_sid %in% rownames(demo_data)[complete.cases(demo_data[, covars])]
mk_files <- mk_files[mk_ok]
mk_sid   <- mk_sid[mk_ok]

mk_obj <- methRead(as.list(mk_files), as.list(mk_sid), assembly = "hg38", pipeline = "amp",
                   header = TRUE, sep = "\t", context = "CpG", resolution = "base",
                   treatment = ifelse(demo_data[mk_sid, "Status"] == "exposed", 1, 0),
                   dbtype = NA, mincov = 10)

## off-target positions, as at CpG level; a participant with nothing but chr4
## calls keeps them, because an empty sample stops unite()
for (i in seq_along(mk_obj)) {
  mr <- mk_obj[[i]]
  if (any(mr$chr != "chr4")) mr <- mr[mr$chr != "chr4", ]
  mk_obj[[i]] <- mr[!(mr$chr == "chr11" & mr$start > 78232764), ]
}
mk_obj  <- filterByCoverage(mk_obj, lo.count = 10, hi.perc = 99.9)
mk_meth <- methylKit::unite(mk_obj, destrand = TRUE, min.per.group = 20L)

## --- regions tested as units ------------------------------------------------
reg_counts <- regionCounts(mk_meth, regions = region_gr, cov.bases = 0)
reg_dat    <- getData(reg_counts)
mk_reg <- getData(calculateDiffMeth(reg_counts, covariates = demo_data[reg_counts@sample.ids, covars],
                                    overdispersion = "MN", test = "Chisq", adjust = "BH"))
mk_reg$region <- region_gr$region[match(paste(mk_reg$chr, mk_reg$start),
                                        paste(as.character(seqnames(region_gr)), start(region_gr)))]
mk_reg$n_cpg  <- countOverlaps(region_gr, as(mk_meth, "GRanges"))[match(mk_reg$region, region_gr$region)]

## pooled methylation per group: methylated reads as a percentage of all reads
nmr <- reg_counts@treatment == 0                           # reg_dat rows = mk_reg rows
mk_reg$NMR <- 100 * rowSums(reg_dat[, reg_counts@numCs.index[nmr]], na.rm = TRUE) /
                    rowSums(reg_dat[, reg_counts@coverage.index[nmr]], na.rm = TRUE)
mk_reg$MRR <- 100 * rowSums(reg_dat[, reg_counts@numCs.index[!nmr]], na.rm = TRUE) /
                    rowSums(reg_dat[, reg_counts@coverage.index[!nmr]], na.rm = TRUE)

## a region averages over its CpGs, so the cut-off is 1 percentage point
## (single CpGs keep 5 pp, 11_figure2_tableS6.R)
mk_reg$dmr <- mk_reg$qvalue < 0.05 & abs(mk_reg$meth.diff) >= 1
mk_reg <- mk_reg[order(mk_reg$pvalue), c("region", "chr", "start", "end", "n_cpg",
                                         "NMR", "MRR", "meth.diff", "pvalue", "qvalue", "dmr")]
stopifnot(setequal(mk_reg$region[mk_reg$dmr], dmr))        # RAD52 -> outcome RAD52_region

write.csv(mk_reg, file.path(tab_dir, "TableS7_region_differential_methylation.csv"),
          row.names = FALSE)

## --- per-participant methylation of each region -----------------------------
reg_pm <- 100 * as.matrix(reg_dat[, reg_counts@numCs.index]) /
                as.matrix(reg_dat[, reg_counts@coverage.index])
reg_pm[!is.finite(reg_pm)] <- NA                           # no reads in that region
dimnames(reg_pm) <- list(region_gr$region[match(paste(reg_dat$chr, reg_dat$start),
                                                paste(as.character(seqnames(region_gr)), start(region_gr)))],
                         reg_counts@sample.ids)
write.csv(t(reg_pm), file.path(proc_dir, "processed_region_meth_data.csv"))

cat("regions tested:", nrow(mk_reg), "| differentially methylated:",
    paste(mk_reg$region[mk_reg$dmr], collapse = ", "), "\n")
print(mk_reg, digits = 4, row.names = FALSE)
