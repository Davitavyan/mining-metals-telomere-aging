## ---------------------------------------------------------------------------
##  22_figureS6_S7.R
##  Supplementary Figures S6 and S7: the mixture models of Figure 3 fitted
##  separately within each region of residence.
##
##    S6  element weights, NMR (A-C) next to MRR (D-F): WQS, qgcomp, BKMR
##    S7  the methods that put each element above its threshold, NMR (A) and
##        MRR (B)
##
##  Within a region each model has 21-37 participants for 19 elements and four
##  covariates, so qgcomp rests on its Bayesian ridge prior; these results are
##  exploratory next to the combined models.
##
##  Inputs   results/processed/mixture_weights.rds (07_mixture_results.R)
##  Outputs  results/figures/FigureS6_mixture_weights_by_group.pdf
##           results/figures/FigureS7_mixture_selection_by_group.pdf
##  Paper    Supplementary Figures S6 and S7
## ---------------------------------------------------------------------------

source("R/00_setup.R")
source("R/mixture_plot_helpers.R")
library(patchwork)

mix <- readRDS(file.path(proc_dir, "mixture_weights.rds"))
stopifnot("by-group cluster results are missing" = isTRUE(mix$grp_ready))
mix_w_g <- mix$mix_w_g

out_main <- names(outcomes)[!(grepl("^chr", names(outcomes)) | grepl("^chr", outcomes))]

grp_w <- function(g) {
  w <- mix_w_g[mix_w_g$group == g, ]
  w$outcome <- factor(w$outcome, levels = names(outcomes))
  w$metal   <- factor(w$metal, levels = rev(sort(unique(w$metal))))
  w
}
w_nmr <- grp_w("NMR"); thr_nmr <- unique(w_nmr[, c("outcome", "method", "threshold")])
w_mrr <- grp_w("MRR"); thr_mrr <- unique(w_mrr[, c("outcome", "method", "threshold")])
grp_fill <- c(NMR = "#8DA0CB", MRR = "#FFCFBB")

## --- Supplementary Figure S6: weights ---------------------------------------
grp_weights <- function(outs) {
  nmr <- wrap_plots(mix_rows(w_nmr, thr_nmr, outs, grp_fill[["NMR"]],
                             c("A.", "B.", "C."), lab_pt = 9.3), ncol = 1)
  mrr <- wrap_plots(mix_rows(w_mrr, thr_mrr, outs, grp_fill[["MRR"]],
                             c("D.", "E.", "F."), lab_pt = 9.3), ncol = 1)
  wrap_plots(nmr, mrr, nrow = 1) +
    plot_annotation(theme = theme(plot.margin = margin(3, 10, 2, 3))) &
    theme(plot.tag     = element_text(face = "bold", size = 17, hjust = 0, vjust = 1,
                                      margin = margin(r = -15)),
          plot.title   = element_text(face = "bold", size = 8.3, margin = margin(b = 4)),
          axis.text.y  = element_text(face = "bold", size = 8.3, colour = "black"),
          axis.text.x  = element_text(face = "bold", size = 9.3, colour = "black"),
          axis.title.x = element_text(face = "bold.italic", size = 12.8))
}
ggsave(file.path(fig_dir, "FigureS6_mixture_weights_by_group.pdf"), grp_weights(out_main),
       width = 2 * (0.1 + 1.97 * length(out_main)), height = 9.9)

## --- Supplementary Figure S7: selection grids -------------------------------
grp_sel <- function(outs) {
  n   <- length(outs)
  mar <- margin(4, 72 * (max(1.15 + 1.02 * n, 5) - 0.575 - 1.024 * n), 4, 2)
  (sel_plot(w_nmr, outs, "A.", "Metals above threshold, by method (NMR)", txt_pt = 17.2) +
     theme(plot.margin = mar) |
   sel_plot(w_mrr, outs, "B.", "Metals above threshold, by method (MRR)", txt_pt = 17.2) +
     theme(plot.margin = mar)) +
    plot_layout(guides = "collect") +
    plot_annotation(theme = theme(plot.margin = margin(11, 2, 2, 4))) &
    theme(legend.position      = "bottom",
          plot.tag             = element_text(face = "bold", size = 28.5, hjust = 0, vjust = 1),
          plot.tag.position    = c(0, 1),
          plot.title           = element_text(face = "bold", size = 14.8,
                                              margin = margin(l = 32, b = 3)),
          plot.subtitle        = element_text(size = 13.1, margin = margin(l = 32, b = 4)),
          axis.text.y          = element_text(face = "bold", size = 17.8, colour = "black"),
          legend.title         = element_text(face = "bold.italic", size = 22),
          legend.text          = element_text(size = 17.8, margin = margin(l = 6)),
          legend.key.size      = unit(28, "pt"),
          legend.key.spacing.x = unit(18, "pt"))
}
ggsave(file.path(fig_dir, "FigureS7_mixture_selection_by_group.pdf"), grp_sel(out_main),
       width = 2 * max(1.15 + 1.02 * length(out_main), 5), height = 9.9)
