## ---------------------------------------------------------------------------
##  11_figure2_tableS6.R
##  Figure 2 and Supplementary Table S6.
##
##  Figure 2A  genomic context of each differentially methylated CpG: the
##             transcripts of the gene over a 10 kb window on either side of
##             the site, with the methylation difference below. One PDF per
##             gene; the three panels are assembled into Figure 2A.
##  Figure 2B  volcano plot of the methylation difference against the
##             methylKit q-value over all 245 CpGs.
##
##  A CpG is called differentially methylated at q < 0.05 and an absolute
##  difference of at least 5 percentage points, which the three CpGs of
##  00_setup.R meet.
##
##  Inputs   results/tables/methyl_annot_df.csv,
##           results/processed/processed_meth_data.csv     (03_methylation_cpg.R)
##  Outputs  results/figures/Figure2A_context_IPO7.pdf
##           results/figures/Figure2A_context_RAD52.pdf
##           results/figures/Figure2A_context_TERC.pdf
##           results/figures/Figure2B_volcano.pdf
##           results/tables/TableS6_differential_methylation_CpGs.csv
##  Paper    Figure 2A and 2B; Supplementary Table S6
## ---------------------------------------------------------------------------

source("R/00_setup.R")
library(Gviz)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(EnhancedVolcano)

annot <- read.csv(file.path(tab_dir, "methyl_annot_df.csv"))
meth  <- read.csv(file.path(proc_dir, "processed_meth_data.csv"), row.names = 1)
stopifnot(setequal(annot$site, colnames(meth)))

## --- the differentially methylated CpGs ------------------------------------
discovery <- annot[annot$qvalue < 0.05 & abs(annot$meth.diff) >= 5, ]
discovery <- discovery[order(discovery$qvalue), ]
stopifnot(setequal(discovery$site, dmc))

dmc_tab <- discovery[, c("site", "SYMBOL", "annotation", "distanceToTSS",
                         "meth.diff", "pvalue", "qvalue")]
dmc_tab$n <- colSums(!is.na(meth[, dmc_tab$site]))

## every tested CpG with its annotation, ordered by q-value
write.csv(annot[order(annot$qvalue), ],
          file.path(tab_dir, "TableS6_differential_methylation_CpGs.csv"), row.names = FALSE)

cat(sum(annot$qvalue < 0.05), "CpGs with FDR < 0.05;", nrow(dmc_tab),
    "also reach 5 percentage points\n")
print(dmc_tab, row.names = FALSE)

## --- Figure 2A: genomic context --------------------------------------------
txdb   <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
window <- 10000

for (i in seq_len(nrow(dmc_tab))) {
  s    <- dmc_tab$site[i]
  chr  <- sub("_.*", "", s)
  pos  <- as.numeric(sub(".*_", "", s))
  gene <- dmc_gene[[s]]

  tracks <- list(
    GenomeAxisTrack(),
    GeneRegionTrack(txdb, chromosome = chr, start = pos - window, end = pos + window,
                    name = paste(gene, "Transcripts"), showId = TRUE,
                    transcriptAnnotation = "transcript", shape = "arrow",
                    fill = "skyblue", background.title = "darkblue"),
    DataTrack(data = dmc_tab$meth.diff[i], start = pos, end = pos, chromosome = chr,
              genome = "hg38", name = "Meth Diff", type = "p", cex = 2, col = "red"))
  main <- sprintf("Genomic Context of %s Methylation\n%s:%d   FDR=%.4g   meth.diff=%.3f",
                  gene, chr, pos, dmc_tab$qvalue[i], dmc_tab$meth.diff[i])

  pdf(file.path(fig_dir, paste0("Figure2A_context_", gene, ".pdf")), width = 10, height = 5)
  plotTracks(tracks, from = pos - window, to = pos + window, main = main, cex.main = 1)
  dev.off()
}

## --- Figure 2B: volcano ----------------------------------------------------
vol_lab <- ifelse(annot$site %in% dmc,
                  paste0(sub("_", ":", annot$site), " (", dmc_gene[annot$site], ")"), "")
fig2b <- EnhancedVolcano(
  annot, lab = vol_lab, selectLab = vol_lab[vol_lab != ""],
  x = "meth.diff", y = "qvalue", pCutoff = 0.05, FCcutoff = 5,
  xlab = "Meth Diff. (%)", ylab = "-Log10(FDR)",
  title = "Differential Methylation Volcano Plot", subtitle = NULL,
  caption = paste("total =", nrow(annot), "variables"),
  pointSize = 3, labSize = 3.5, colAlpha = 0.6,
  col = c("grey30", "forestgreen", "royalblue", "red2"),
  legendLabels = c("NS", "Meth Diff", "FDR", "FDR & Meth Diff"),
  legendPosition = "bottom", drawConnectors = TRUE, widthConnectors = 0.5,
  colConnectors = "black", max.overlaps = Inf)
ggsave(file.path(fig_dir, "Figure2B_volcano.pdf"), fig2b, width = 7, height = 7)
