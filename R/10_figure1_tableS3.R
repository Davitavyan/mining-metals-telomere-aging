## ---------------------------------------------------------------------------
##  10_figure1_tableS3.R
##  Figure 1 and Supplementary Table S3.
##
##  Telomere length (qPCR), the Olive tail moment of the alkaline comet assay
##  and predicted RNA age, each regressed on region of residence, age, smoking,
##  sex and BMI. Figure 1 shows one panel per outcome: the coefficient of every
##  term with its 95 % confidence interval, bold where p < 0.05.
##
##  Predicted RNA age is z-standardised in the figure, so its coefficients are
##  in SD units there; Supplementary Table S3 gives them in years.
##
##  Inputs   results/processed/processed_demo_full.csv (01_preprocess.R)
##  Outputs  results/figures/Figure1_biomarker_models.pdf
##           results/tables/TableS3_biomarker_models.csv
##  Paper    Figure 1A, 1B and 1C; Supplementary Table S3
## ---------------------------------------------------------------------------

source("R/00_setup.R")
library(gridExtra)

demo_full <- read.csv(file.path(proc_dir, "processed_demo_full.csv"), row.names = 1)
demo_full$Status <- factor(demo_full$Status, levels = c("unexposed", "exposed"))

## --- models, in the measured units of each outcome (Supplementary Table S3) -
bio_coef <- do.call(rbind, lapply(names(bio_lab), function(v) {
  fit <- lm(reformulate(c("Status", covars), v), data = demo_full)
  co  <- summary(fit)$coefficients
  ci  <- confint(fit)
  data.frame(outcome = v, term = rownames(co), estimate = co[, 1], conf.low = ci[, 1],
             conf.high = ci[, 2], p.value = co[, 4], n = nobs(fit), row.names = NULL)
}))
bio_coef <- bio_coef[bio_coef$term != "(Intercept)", ]
bio_coef$term[bio_coef$term == "Statusexposed"] <- "Status(MRR)"

write.csv(bio_coef, file.path(tab_dir, "TableS3_biomarker_models.csv"), row.names = FALSE)

## --- figure ----------------------------------------------------------------
## predicted RNA age is shown in SD units, so that the three panels are
## comparable; the other two outcomes keep their measured units
fig_dat <- demo_full
fig_dat$predicted_RNAAge <- as.numeric(scale(fig_dat$predicted_RNAAge))

fig_coef <- do.call(rbind, lapply(names(bio_lab), function(v) {
  fit <- lm(reformulate(c("Status", covars), v), data = fig_dat)
  co  <- summary(fit)$coefficients
  ci  <- confint(fit)
  data.frame(outcome = v, term = rownames(co), estimate = co[, 1], conf.low = ci[, 1],
             conf.high = ci[, 2], p.value = co[, 4], n = nobs(fit), row.names = NULL)
}))
fig_coef <- fig_coef[fig_coef$term != "(Intercept)", ]
fig_coef$term[fig_coef$term == "Statusexposed"] <- "Status(MRR)"

fig_coef$term  <- factor(fig_coef$term, levels = c("Age", "BMI", "Gender", "Smoking", "Status(MRR)"))
fig_coef$label <- sprintf("CI: [%.2f, %.2f]\np=%.3g", fig_coef$conf.low, fig_coef$conf.high,
                          fig_coef$p.value)
fig_coef$sig   <- ifelse(fig_coef$p.value < 0.05, "bold", "plain")

forest <- lapply(names(bio_lab), function(v) {
  d <- fig_coef[fig_coef$outcome == v, ]
  ggplot(d, aes(term, estimate)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "red") +
    geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = 0.2) +
    geom_point() +
    geom_text(aes(label = label, fontface = sig), vjust = -0.3, hjust = -0.05, size = 2.5) +
    coord_flip() +
    labs(title = paste0(bio_lab[[v]], "  (n = ", d$n[1], ")"), x = NULL, y = "Estimate (95% CI)") +
    theme_bw(10)
})

fig1 <- arrangeGrob(grobs = forest, ncol = 1)
ggsave(file.path(fig_dir, "Figure1_biomarker_models.pdf"), fig1, width = 6, height = 9)

print(bio_coef[bio_coef$term == "Status(MRR)", ], row.names = FALSE)
