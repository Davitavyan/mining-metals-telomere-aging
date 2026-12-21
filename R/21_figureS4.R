## ---------------------------------------------------------------------------
##  21_figureS4.R
##  Supplementary Figure S4: the telomere maintenance pathway nodes whose PSF
##  scores differ between regions of residence at nominal p < 0.05, with RAD52
##  in bold as the only node with a higher score in MRR.
##
##  p-values come from the models of 05_psf_models.R (Supplementary Table S8);
##  none of the 89 tested nodes reaches FDR < 0.05.
##
##  Inputs   results/processed/psf_fits.rds,
##           results/tables/TableS8_psf_node_models.csv   (05_psf_models.R)
##  Output   results/figures/FigureS4_psf_nodes.pdf
##  Paper    Supplementary Figure S4
## ---------------------------------------------------------------------------

source("R/00_setup.R")

psf     <- readRDS(file.path(proc_dir, "psf_fits.rds"))
d       <- psf$data
psf_res <- read.csv(file.path(tab_dir, "TableS8_psf_node_models.csv"))

psf_long <- do.call(rbind, lapply(psf_report, function(g)
  data.frame(gene = g, Group = group_lab[as.character(d$Status)], value = d[, g])))
psf_long$gene  <- factor(psf_long$gene, levels = psf_report)
psf_long$Group <- factor(psf_long$Group, levels = c("NMR", "MRR"))

lab <- psf_res[match(psf_report, psf_res$node), ]
psf_lab <- data.frame(
  gene  = factor(psf_report, levels = psf_report),
  label = paste0("p = ", signif(lab$p, 3)),
  face  = ifelse(lab$node == "RAD52", "bold.italic", "italic"),
  y     = sapply(psf_report, function(g) max(psf_long$value[psf_long$gene == g])))

p_psf <- ggplot(psf_long, aes(Group, value)) +
  geom_boxplot(aes(fill = Group), colour = "grey25", alpha = 0.9, outlier.shape = NA) +
  geom_jitter(width = 0.18, size = 1.3, alpha = 0.45, colour = "black") +
  geom_text(data = psf_lab, aes(x = 1.5, y = y, label = label, fontface = face),
            inherit.aes = FALSE, size = 3.2, vjust = -0.2) +
  facet_wrap(~ gene, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = col_fill, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  labs(x = NULL, y = "PSF score") +
  theme_minimal(base_size = 13) +
  theme(strip.text = element_text(face = "bold.italic"),
        axis.text.x = element_text(face = "bold"),
        panel.grid.major.x = element_blank())

ggsave(file.path(fig_dir, "FigureS4_psf_nodes.pdf"), p_psf, width = 8, height = 7)
