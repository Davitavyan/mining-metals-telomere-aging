## ---------------------------------------------------------------------------
##  install_packages.R
##  Installs the packages the pipeline uses. Run once:
##      Rscript env/install_packages.R
##
##  R 4.1 or later. The mixture scripts in server/ need only the four packages
##  of the "mixture models" block and can be installed on the cluster alone.
## ---------------------------------------------------------------------------

cran <- c(
  ## figures and tables
  "ggplot2", "patchwork", "gridExtra", "scales",
  ## input files
  "readxl",
  ## mixture models (also the only ones the cluster needs)
  "gWQS", "qgcomp", "bkmr", "caret",
  ## power and effect sizes
  "pwr"
)

bioc <- c(
  "methylKit",                            # methylation calling and testing
  "ChIPseeker",                           # annotation of the CpGs
  "TxDb.Hsapiens.UCSC.hg38.knownGene",    # hg38 transcript model
  "org.Hs.eg.db",                         # gene identifiers
  "Gviz",                                 # genomic context panels (Figure 2A)
  "EnhancedVolcano",                      # volcano plot (Figure 2B)
  "RNAAgeCalc"                            # transcriptomic age
)

missing_cran <- setdiff(cran, rownames(installed.packages()))
if (length(missing_cran)) install.packages(missing_cran, repos = "https://cloud.r-project.org")

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
missing_bioc <- setdiff(bioc, rownames(installed.packages()))
if (length(missing_bioc)) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)

cat("\nInstalled versions\n")
print(installed.packages()[intersect(c(cran, bioc), rownames(installed.packages())), "Version",
                           drop = FALSE])
