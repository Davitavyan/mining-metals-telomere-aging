## ---------------------------------------------------------------------------
##  32_tableS5.R
##  Supplementary Table S5: bisulfite conversion efficiency per library.
##
##  Cytosines in CHG context are essentially unmethylated in blood cells, so
##  the methylated reads called there measure non-conversion. For each library,
##  positions covered by at least 100 reads are kept and the number of
##  methylated reads per position is tabulated. A flat background is estimated
##  as the median frequency within the interquartile range of that distribution
##  and subtracted; what remains at the low end is summed, expressed as a
##  percentage of all reads at the retained positions, and subtracted from 100.
##
##  Inputs   data/bedgraphs/*_CHG.bedGraph  (MethylDackel, see
##                                           shell/bisulfite_preprocessing.sh)
##  Output   results/tables/TableS5_bisulfite_conversion_efficiency.csv
##  Paper    Supplementary Table S5
## ---------------------------------------------------------------------------

source("R/00_setup.R")

bg_dir    <- file.path(raw_dir, "bedgraphs")
ncv_level <- 100                       # minimum coverage of a CHG position
exclude_prefix <- c("3F-1", "3H")      # libraries not part of the study

read_bedgraph_methyl <- function(f) {
  df <- read.table(f, header = FALSE, sep = "\t", skip = 1,
                   col.names = c("seq", "beg", "end", "ipct", "nme", "num"))
  df$ncv <- df$nme + df$num
  df
}

chg_files <- list.files(bg_dir, pattern = "_CHG\\.bedGraph$", full.names = TRUE)
stopifnot("no *_CHG.bedGraph files found in data/bedgraphs" = length(chg_files) > 0)
samples   <- sub("_CHG\\.bedGraph$", "", basename(chg_files))

keep      <- !grepl(paste0("^(", paste(exclude_prefix, collapse = "|"), ")"), samples)
chg_files <- chg_files[keep]
samples   <- samples[keep]

conv_eff <- do.call(rbind, lapply(seq_along(samples), function(i) {
  d    <- read_bedgraph_methyl(chg_files[i])
  d_hi <- d[d$ncv >= ncv_level, ]

  raw_freq <- as.data.frame(table(d_hi$nme))
  colnames(raw_freq) <- c("nme", "Freq")
  raw_freq$nme <- as.numeric(as.character(raw_freq$nme))

  freq <- data.frame(nme = 0:max(raw_freq$nme))
  freq$Freq <- raw_freq$Freq[match(freq$nme, raw_freq$nme)]
  freq$Freq[is.na(freq$Freq)] <- 0

  q1 <- quantile(freq$nme, 0.25)
  q3 <- quantile(freq$nme, 0.75)
  n_bkg <- median(freq$Freq[freq$nme > q1 & freq$nme < q3])
  if (is.na(n_bkg)) n_bkg <- 0
  idx  <- seq_len(floor(q1))
  n_me <- sum(pmax(freq$Freq[idx] - n_bkg, 0) * (idx - 1))

  data.frame(Sample = samples[i], n_positions = nrow(d_hi),
             non_conversion_pct = 100 * n_me / sum(d_hi$ncv))
}))
conv_eff$conv_eff_pct <- 100 - conv_eff$non_conversion_pct

write.csv(conv_eff, file.path(tab_dir, "TableS5_bisulfite_conversion_efficiency.csv"),
          row.names = FALSE)
cat("libraries:", nrow(conv_eff),
    "| conversion efficiency: min", sprintf("%.2f", min(conv_eff$conv_eff_pct)),
    "%, median", sprintf("%.2f", median(conv_eff$conv_eff_pct)), "%\n")
