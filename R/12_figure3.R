## ---------------------------------------------------------------------------
##  12_figure3.R
##  Figure 3: element mixtures and telomere length, DNA damage, predicted RNA
##  age and the two RAD52 measures, in MRR and NMR participants combined.
##
##    A  WQS weights of the positive index, mean and 2.5th-97.5th percentile
##       over the 100 repetitions
##    B  qgcomp weights, |beta| of each element over the sum of |beta|
##    C  BKMR posterior inclusion probabilities, outcome split at its median
##    D  the methods that put each element above its threshold
##
##  The dashed line is the method's threshold (1/19 for WQS and qgcomp, 0.5 for
##  BKMR) and coloured bars mark the elements above it. The five outcomes shown
##  are the non-CpG ones; the three CpG outcomes are reported in
##  Supplementary Table S10.
##
##  Inputs   results/processed/mixture_weights.rds (07_mixture_results.R)
##  Output   results/figures/Figure3_mixtures_combined.pdf
##  Paper    Figure 3
## ---------------------------------------------------------------------------

source("R/00_setup.R")
source("R/mixture_plot_helpers.R")
library(patchwork)

mix_w <- readRDS(file.path(proc_dir, "mixture_weights.rds"))$mix_w
mix_w$outcome <- factor(mix_w$outcome, levels = names(outcomes))
mix_w$metal   <- factor(mix_w$metal, levels = rev(sort(unique(mix_w$metal))))
thr_w <- unique(mix_w[, c("outcome", "method", "threshold")])

## the five non-CpG outcomes (CpG outcomes are named chr...)
out_main <- names(outcomes)[!(grepl("^chr", names(outcomes)) | grepl("^chr", outcomes))]

## rows A-C on the left, panel D on the right
mix_fig <- function(outs, set_lab) {
  rows <- wrap_plots(mix_rows(mix_w, thr_w, outs, "#b2182b", c("A.", "B.", "C.")), ncol = 1) +
    plot_annotation(title = paste0("Metal mixture weights, ", set_lab),
                    theme = theme(plot.title = element_text(face = "bold", size = 10,
                                                            margin = margin(b = 4)),
                                  plot.margin = margin(4, 0, 0, 4)))
  n   <- length(outs)
  d_w <- max(1.23 + 1.04 * n, 5.4)                 # panel D width in inches, tiles ~1.04 in
  sel <- sel_plot(mix_w, outs, "D.", paste0("Metals above threshold, by method (", set_lab, ")")) +
    theme(plot.margin = margin(4, 72 * (d_w - 0.68 - 1.04 * n), 4, 2))  # room for rotated labels
  wrap_plots(wrap_elements(full = rows), wrap_elements(full = sel), nrow = 1,
             widths = c(0.2 + 1.9 * n, d_w)) &
    theme(plot.margin = margin(3.5, 0, 0, 0))
}
mix_fig_w <- function(outs) 0.2 + 1.9 * length(outs) + max(1.23 + 1.04 * length(outs), 5.4)

p_mix <- mix_fig(out_main, "MRR + NMR")
ggsave(file.path(fig_dir, "Figure3_mixtures_combined.pdf"), p_mix,
       width = mix_fig_w(out_main), height = 9.6)
