## ---------------------------------------------------------------------------
##  31_tableS4_S9.R
##  Supplementary Tables S4 and S9: observed effect sizes and the smallest
##  effect each model could detect with 80 % power at alpha = 0.05.
##
##  Observed (post hoc) power is deliberately not reported: for a fixed design
##  it is a monotone function of the p-value and carries no information beyond
##  it. The minimum detectable effect does not depend on the estimate.
##  Cohen's d is given for the binary region term only, from its t statistic
##  and the actual unbalanced group sizes, d = t * sqrt(1/n1 + 1/n2).
##
##  Inputs   results/processed/processed_demo_full.csv (01_preprocess.R)
##           results/processed/psf_fits.rds            (05_psf_models.R)
##  Outputs  results/tables/TableS4_effect_sizes_biomarkers.csv
##           results/tables/TableS9_effect_sizes_psf_nodes.csv
##  Paper    Supplementary Tables S4 and S9
## ---------------------------------------------------------------------------

source("R/00_setup.R")
library(pwr)

lm_effect_table <- function(category, variable, fit) {
  co     <- summary(fit)$coefficients
  v      <- df.residual(fit)
  n      <- nobs(fit)
  r2     <- summary(fit)$r.squared
  u_full <- sum(!is.na(coef(fit))) - 1
  fstat  <- summary(fit)$fstatistic
  grp_n  <- table(model.frame(fit)$Status)
  d_fac  <- sqrt(1 / grp_n[[1]] + 1 / grp_n[[2]])

  mde_full <- pwr.f2.test(u = u_full, v = v, power = 0.80, sig.level = 0.05)$f2
  mde_one  <- pwr.f2.test(u = 1,      v = v, power = 0.80, sig.level = 0.05)$f2

  overall <- data.frame(
    Category = category, Variable = variable, Term = "Overall model",
    `Test Type` = "F test (all predictors)",
    `Predictors (u)` = u_full, `Error df (v)` = v, `Sample Size (N)` = n,
    `Observed R2 / partial R2` = r2,
    `Observed f2` = r2 / (1 - r2),
    `Observed d` = NA_real_,
    `p value` = unname(pf(fstat[1], fstat[2], fstat[3], lower.tail = FALSE)),
    `Detectable f2 (80% power)` = mde_full,
    `Detectable partial R2 (80% power)` = mde_full / (1 + mde_full),
    `Detectable d (80% power)` = NA_real_,
    check.names = FALSE, row.names = NULL)

  terms <- rownames(co)[rownames(co) != "(Intercept)"]
  per_term <- do.call(rbind, lapply(terms, function(term) {
    t_val     <- co[term, "t value"]
    is_status <- grepl("^Status", term)
    data.frame(
      Category = category, Variable = variable,
      Term = sub("^Status.*", "Status", term),
      `Test Type` = "Partial F test (single term)",
      `Predictors (u)` = 1, `Error df (v)` = v, `Sample Size (N)` = n,
      `Observed R2 / partial R2` = t_val^2 / (t_val^2 + v),
      `Observed f2` = t_val^2 / v,
      `Observed d` = if (is_status) abs(t_val) * d_fac else NA_real_,
      `p value` = co[term, "Pr(>|t|)"],
      `Detectable f2 (80% power)` = mde_one,
      `Detectable partial R2 (80% power)` = mde_one / (1 + mde_one),
      `Detectable d (80% power)` = if (is_status) sqrt(mde_one * v) * d_fac else NA_real_,
      check.names = FALSE, row.names = NULL)
  }))

  rbind(overall, per_term)
}

## --- Table S4: the three biomarker models of Figure 1 -----------------------
demo_full <- read.csv(file.path(proc_dir, "processed_demo_full.csv"), row.names = 1)
demo_full$Status <- factor(demo_full$Status, levels = c("unexposed", "exposed"))

bio_eff <- do.call(rbind, lapply(names(bio_lab), function(v) {
  fit <- lm(reformulate(c("Status", covars), v), data = demo_full)
  lm_effect_table("Biomarkers", bio_lab[[v]], fit)
}))
write.csv(bio_eff[, -1], file.path(tab_dir, "TableS4_effect_sizes_biomarkers.csv"),
          row.names = FALSE)

## --- Table S9: the 11 PSF nodes of Supplementary Figure S4 ------------------
psf_fit <- readRDS(file.path(proc_dir, "psf_fits.rds"))$fits
psf_eff <- do.call(rbind, lapply(psf_report, function(g)
  lm_effect_table("PSF_nodes", g, psf_fit[[g]])))
write.csv(psf_eff, file.path(tab_dir, "TableS9_effect_sizes_psf_nodes.csv"), row.names = FALSE)

print(bio_eff[bio_eff$Term == "Status", c("Variable", "Observed d", "Detectable d (80% power)")],
      row.names = FALSE)
