## ---------------------------------------------------------------------------
##  20_figureS1.R
##  Supplementary Figure S1: predicted RNA age, telomere length and DNA damage
##  without covariate adjustment. The three panels are written separately and
##  assembled into one figure.
##
##    S1A  mean chronological age and mean predicted RNA age per group,
##         Wilcoxon rank-sum test
##    S1B  Olive tail moment against telomere length, both as z-scores, with a
##         linear fit, its 95 % band and Spearman's rank correlation
##    S1C  telomere length by qPCR and by Q-FISH, as z-scores over all
##         participants measured by each assay; the points of one panel are
##         coloured by the other assay's high/low split, so grey marks a
##         participant that assay did not measure
##
##  Inputs   results/processed/processed_demo_data.csv,
##           results/processed/processed_demo_full.csv   (01_preprocess.R)
##  Outputs  results/figures/FigureS1A_age_bars.pdf
##           results/figures/FigureS1B_telomere_vs_comet.pdf
##           results/figures/FigureS1C_telomere_assays.pdf
##           results/tables/telomere_assay_comparison.csv  (Results text)
##  Paper    Supplementary Figure S1
## ---------------------------------------------------------------------------

source("R/00_setup.R")

demo_data <- read.csv(file.path(proc_dir, "processed_demo_data.csv"), row.names = 1)
demo_full <- read.csv(file.path(proc_dir, "processed_demo_full.csv"), row.names = 1)
demo_full$Status <- factor(demo_full$Status, levels = c("unexposed", "exposed"))

## --- S1A: chronological age and predicted RNA age ---------------------------
age_lab <- c(Age = "Chronological Age", predicted_RNAAge = "Predicted RNA Age")

d1a <- demo_data[complete.cases(demo_data[, names(age_lab)]), ]
age_long <- data.frame(
  group   = rep(group_lab[as.character(d1a$Status)], length(age_lab)),
  measure = rep(names(age_lab), each = nrow(d1a)),
  value   = c(d1a$Age, d1a$predicted_RNAAge))
age_long$group   <- factor(age_long$group, levels = c("MRR", "NMR"))
age_long$measure <- factor(age_long$measure, levels = names(age_lab))

age_mean <- aggregate(value ~ group + measure, data = age_long, FUN = mean)

age_p <- data.frame(measure = factor(names(age_lab), levels = names(age_lab)), p = NA, y = NA)
for (i in seq_along(age_lab)) {
  m  <- names(age_lab)[i]
  dd <- age_long[age_long$measure == m, ]
  age_p$p[i] <- suppressWarnings(wilcox.test(value ~ group, data = dd, exact = TRUE)$p.value)
  age_p$y[i] <- max(age_mean$value[age_mean$measure == m]) + 2
}
age_p$label <- paste0("p-value=", signif(age_p$p, 2))

p_age <- ggplot(age_mean, aes(x = group, y = value, fill = group)) +
  geom_col(width = 0.6) +
  geom_segment(data = age_p, aes(x = 1, xend = 2, y = y, yend = y), inherit.aes = FALSE) +
  geom_text(data = age_p, aes(x = 1.5, y = y, label = label),
            vjust = -0.5, size = 3.5, inherit.aes = FALSE) +
  facet_wrap(~ measure, labeller = as_labeller(age_lab)) +
  scale_fill_manual(values = col_fill) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Mean Age") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none",
        strip.text   = element_text(face = "bold.italic"),
        axis.text.x  = element_text(face = "bold.italic", size = 14),
        axis.title.y = element_text(face = "bold"),
        panel.grid.major.x = element_blank())
ggsave(file.path(fig_dir, "FigureS1A_age_bars.pdf"), p_age, width = 7, height = 3.5)

## --- S1B: telomere length against the Olive tail moment ---------------------
d <- demo_data[complete.cases(demo_data[, c("tel.corrected", "comet_OliveMoment")]), ]
d[, c("tel_z", "comet_z")] <- scale(d[, c("tel.corrected", "comet_OliveMoment")])
ct <- cor.test(d$tel.corrected, d$comet_OliveMoment, method = "spearman", exact = FALSE)

p_telcom <- ggplot(d, aes(tel_z, comet_z)) +
  geom_point(size = 1.5) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey40") +
  annotate("text", x = min(d$tel_z), y = max(d$comet_z), hjust = 0, size = 4, fontface = "italic",
           label = sprintf("Spearman R = %.2f, p = %s", ct$estimate, signif(ct$p.value, 2))) +
  labs(x = "Telomere Length (z_scores)", y = "comet_OliveMoment (z_scores)") +
  theme_minimal(base_size = 14) +
  theme(axis.title = element_text(face = "bold.italic"))
ggsave(file.path(fig_dir, "FigureS1B_telomere_vs_comet.pdf"), p_telcom, width = 5, height = 4)

## --- S1C: the two telomere assays -------------------------------------------
tel_lab <- c(tel.corrected = "Telomere Length", LTL.Average.a.u. = "FISH - LTL.Average.a.u.")
stopifnot(!anyDuplicated(colnames(demo_full)))

d <- demo_full
d$Group <- factor(group_lab[as.character(d$Status)], levels = c("NMR", "MRR"))
d[, names(tel_lab)] <- scale(d[, names(tel_lab)])

## high/low split at the mean of each assay
d$TelGroup  <- ifelse(d$tel.corrected    > mean(d$tel.corrected,    na.rm = TRUE), "High", "Low")
d$FishGroup <- ifelse(d$LTL.Average.a.u. > mean(d$LTL.Average.a.u., na.rm = TRUE), "High", "Low")

tel_long <- do.call(rbind, lapply(names(tel_lab), function(v) {
  x <- d[!is.na(d[[v]]) & !is.na(d$Group), ]
  data.frame(measure = v, Group = x$Group, value = x[[v]],
             hilo = if (v == "tel.corrected") x$FishGroup else x$TelGroup)
}))
tel_long$measure <- factor(tel_long$measure, levels = names(tel_lab))
tel_long$hilo    <- factor(tel_long$hilo, levels = c("High", "Low"))

tel_p <- do.call(rbind, lapply(names(tel_lab), function(v) {
  x <- tel_long[tel_long$measure == v, ]
  data.frame(measure = v, n = nrow(x),
             p = suppressWarnings(wilcox.test(value ~ Group, data = x, exact = TRUE)$p.value),
             y = max(x$value) * 1.02)
}))
tel_p$measure <- factor(tel_p$measure, levels = names(tel_lab))
tel_p$label   <- paste0("p = ", signif(tel_p$p, 2))

pS1_box <- ggplot(tel_long, aes(Group, value)) +
  geom_boxplot(aes(fill = Group, colour = Group), alpha = 0.9, outlier.shape = NA) +
  geom_jitter(aes(colour = hilo), width = 0.18, size = 1.6, alpha = 0.85,
              show.legend = TRUE, na.rm = FALSE) +
  geom_text(data = tel_p, aes(x = 1.5, y = y, label = label), inherit.aes = FALSE, size = 4) +
  facet_wrap(~ measure, scales = "free_y", labeller = as_labeller(tel_lab),
             strip.position = "left") +
  scale_fill_manual(values = col_fill, name = "Status:") +
  scale_colour_manual(values = c(col_line, col_hilo), na.value = "grey60",
                      name = "TelGroup/FishGroup:",
                      breaks = c("High", "Low"), labels = c("High", "Low")) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 13) +
  theme(strip.placement = "outside",
        strip.text.y.left = element_text(angle = 90, face = "bold.italic"),
        axis.text.x = element_text(face = "italic"),
        panel.grid.major.x = element_blank())
ggsave(file.path(fig_dir, "FigureS1C_telomere_assays.pdf"), pS1_box, width = 7, height = 4)

## group comparison of each assay and agreement between them (Results text)
k_both <- complete.cases(demo_full[, names(tel_lab)])
ct_ag  <- cor.test(demo_full$tel.corrected[k_both], demo_full$LTL.Average.a.u.[k_both],
                   method = "spearman", exact = FALSE)
write.csv(rbind(data.frame(comparison = paste(tel_lab[as.character(tel_p$measure)],
                                              "MRR vs NMR (Wilcoxon)"),
                           r = NA, p = tel_p$p, n = tel_p$n),
                data.frame(comparison = "qPCR vs Q-FISH telomere length (Spearman)",
                           r = unname(ct_ag$estimate), p = ct_ag$p.value, n = sum(k_both))),
          file.path(tab_dir, "telomere_assay_comparison.csv"), row.names = FALSE)
